#!/usr/bin/env python3
"""
Enteroscope AMRfinderPlus Module - antimicrobial resistance analysis with
HTML, TSV, and JSON reporting.

Per-genome outputs (2 files each):
  - {genome}_amrfinder_report.html   (AMR genes + point mutations combined)
  - {genome}_amrfinder_raw.tsv       (merged: Source = AMR / MUTATION)

Batch-level outputs:
  - amrfinder_summary.tsv
  - amrfinder_statistics_summary.tsv
  - amrfinder_summary_report.html
  - amrfinder_summary.json
  - amrfinder_master_summary.json
  - mutation_summary.tsv
  - mutation_summary.html
  - mutation_master_summary.json

Risk tiers are family-based and allele-aware: carbapenemase families are
critical, ESBL/AmpC/qnr families are high risk. Plain and gzip-compressed
(.gz) input files are supported.

Requires the bundled AMRFinderPlus binary in bin/ and a database in
data/amrfinder_db/. Use --update-db or --force-update to download it.
"""

import argparse
import atexit
import glob
import gzip
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

try:
    import psutil
except ImportError:
    psutil = None

REPORT_CSS = """
        * { margin: 0; padding: 0; box-sizing: border-box; }
        body { background: #f8fafc; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; color: #18181b; padding: 20px; min-height: 100vh; }
        .container { max-width: 1400px; margin: 0 auto; }
        .header { background: #0f172a; color: #ffffff; padding: 25px; border-radius: 8px; border-bottom: 4px solid #0f766e; text-align: center; margin-bottom: 25px; }
        .header h1 { font-size: 28px; letter-spacing: 3px; }
        .header p { color: #d4d4d8; margin-top: 6px; font-size: 14px; }
        .quote-container { background: rgba(255, 255, 255, 0.08); border: 1px solid rgba(255, 255, 255, 0.15); padding: 15px 20px; border-radius: 8px; margin-top: 15px; text-align: center; min-height: 70px; display: flex; flex-direction: column; justify-content: center; transition: opacity 0.5s ease-in-out; }
        .quote-text { font-size: 15px; font-style: italic; color: #ffffff; margin-bottom: 6px; }
        .quote-author { font-size: 12px; color: #5eead4; font-weight: bold; }
        .report-section { background: #ffffff; color: #18181b; padding: 25px; border-radius: 8px; margin-bottom: 20px; border: 1px solid #e4e4e7; }
        .report-section h2 { color: #0f172a; border-bottom: 2px solid #0f766e; padding-bottom: 8px; margin-bottom: 18px; font-size: 20px; }
        .report-section h3 { color: #0f172a; margin: 20px 0 10px 0; font-size: 16px; }
        .metrics-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 20px; margin-top: 15px; }
        .metric-card { background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 18px; border-radius: 6px; }
        .metric-label { font-size: 13px; color: #52525b; margin-bottom: 5px; }
        .metric-value { font-size: 24px; font-weight: bold; }
        .stats-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px; margin-bottom: 20px; }
        .stat-card { background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 15px; border-radius: 6px; text-align: center; }
        .stat-value { font-size: 24px; font-weight: bold; margin-bottom: 5px; }
        .stat-label { font-size: 12px; color: #52525b; }
        .summary-table { width: 100%; border-collapse: collapse; margin-top: 20px; font-size: 13px; }
        .summary-table th { background: #0f172a; color: #ffffff; padding: 12px; text-align: left; font-weight: bold; }
        .summary-table td { padding: 10px; border-bottom: 1px solid #e4e4e7; }
        .summary-table tr:nth-child(even) { background-color: #fafafa; }
        .summary-table tr:hover { background-color: #f1f5f9; }
        .critical { background-color: #fee2e2; }
        .high-risk { background-color: #fef3c7; }
        .risk-badge { display: inline-block; background: #b91c1c; color: #ffffff; padding: 4px 10px; border-radius: 12px; margin: 2px; font-size: 12px; font-weight: bold; }
        .warning-badge { display: inline-block; background: #fef3c7; color: #92400e; border: 1px solid #f59e0b; padding: 4px 10px; border-radius: 12px; margin: 2px; font-size: 12px; font-weight: bold; }
        .product-cell { white-space: normal; word-wrap: break-word; max-width: 500px; min-width: 200px; }
        .table-responsive { width: 100%; overflow-x: auto; margin: 20px 0; }
        .note { font-size: 13px; color: #52525b; margin-top: 15px; }
        .footer { text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }
        .footer strong { color: #ffffff; }
        @media (max-width: 768px) { .metrics-grid { grid-template-columns: 1fr; } .summary-table { font-size: 11px; } }
"""

QUOTE_SCRIPT = """
    <script>
        const quotes = [
            {"text": "The important thing is not to stop questioning. Curiosity has its own reason for existing.", "author": "Albert Einstein"},
            {"text": "Science is not only a disciple of reason but also one of romance and passion.", "author": "Stephen Hawking"},
            {"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"},
            {"text": "The good thing about science is that it's true whether or not you believe in it.", "author": "Neil deGrasse Tyson"},
            {"text": "In science, there are no shortcuts to truth.", "author": "Karl Popper"},
            {"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"},
            {"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"},
            {"text": "Research is what I'm doing when I don't know what I'm doing.", "author": "Wernher von Braun"},
            {"text": "The science of today is the technology of tomorrow.", "author": "Edward Teller"}
        ];
        const quoteContainer = document.getElementById('quoteContainer');
        const quoteText = document.getElementById('quoteText');
        const quoteAuthor = document.getElementById('quoteAuthor');
        function showQuote(quote) {
            quoteText.textContent = '"' + quote.text + '"';
            quoteAuthor.textContent = '— ' + quote.author;
        }
        function randomQuote() { return quotes[Math.floor(Math.random() * quotes.length)]; }
        function rotateQuote() {
            quoteContainer.style.opacity = '0';
            setTimeout(() => {
                showQuote(randomQuote());
                quoteContainer.style.opacity = '1';
            }, 500);
        }
        showQuote(randomQuote());
        setInterval(rotateQuote, 10000);
    </script>
"""

CRITICAL_FAMILIES = [
    "blakpc", "blundm", "blavim", "blaimp", "blaoxa48", "blaoxa181",
    "blarges", "blasme", "blaimi", "blanmc", "blagim", "blasim", "blaspm", "blafri",
]

HIGH_FAMILIES = [
    "blactx", "blatem", "blashv", "blaoxa1",
    "blaact", "blamir", "bladha", "blacmy", "blafox", "blaebc", "blaec",
    "qnr",
]

MECHANISM_FAMILIES = {
    "carbapenem_resistance": CRITICAL_FAMILIES,
    "esbl_resistance": ["blactx", "blatem", "blashv", "blaoxa1"],
    "ampc_resistance": ["blaact", "blamir", "bladha", "blacmy", "blafox", "blaebc", "blaec"],
    "fluoroquinolone_resistance": ["qnr"],
    "aminoglycoside_resistance": ["aac", "aph", "ant", "aad"],
}


class EnteroscopeAMRAnalyzer:
    """Run AMRFinderPlus on genomes and produce Enteroscope AMR reports."""

    def __init__(self, cpus: int = None):
        """Initialize the analyzer with resource and database detection."""
        self.logger = self._setup_logging()
        self.module_dir = os.path.dirname(os.path.abspath(__file__))
        self.available_ram = self._get_available_ram()
        self.cpus = cpus or os.cpu_count() or 1
        self.per_job_threads = self.cpus

        self.bundled_amrfinder = os.path.join(self.module_dir, "bin", "amrfinder")
        self.bundled_update = os.path.join(self.module_dir, "bin", "amrfinder_update")
        self.bundled_database = self._get_latest_database()

        if self.bundled_database is None:
            self.logger.warning(
                "No AMRfinderPlus database found. Run with --update-db or --force-update to download."
            )

        self.metadata = {
            "tool_name": "Enteroscope AMRfinderPlus Analysis",
            "version": "1.2.0",
            "authors": ["Brown Beckley"],
            "email": "brownbeckley94@gmail.com",
            "github": "https://github.com/bbeckley-hub",
            "affiliation": "University of Ghana Medical School - Department of Medical Biochemistry",
            "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "amrfinder_version": "Unknown",
            "database_version": self._get_database_version() if self.bundled_database else "Unknown",
        }
        self._temp_files: List[str] = []
        atexit.register(self._cleanup_temp_files)

    def _setup_logging(self) -> logging.Logger:
        """Configure module logging."""
        logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
        return logging.getLogger(__name__)

    def _get_available_ram(self) -> float:
        """Return available RAM in GB, defaulting to 8 when undetectable."""
        if psutil is None:
            return 8.0
        try:
            return psutil.virtual_memory().available / (1024 ** 3)
        except Exception as e:
            self.logger.warning(f"Could not detect RAM: {e}")
            return 8.0

    def _cleanup_temp_files(self) -> None:
        """Remove all remaining temporary files at process exit."""
        for tmp_path in list(self._temp_files):
            self._release_temp_file(tmp_path)

    def _decompress_gzip(self, gz_path: str) -> str:
        """Decompress a .gz file into a temporary plain-text file and return its path."""
        fd, tmp_path = tempfile.mkstemp(suffix=Path(gz_path).stem)
        with gzip.open(gz_path, "rt") as src, os.fdopen(fd, "wt") as dst:
            shutil.copyfileobj(src, dst)
        self._temp_files.append(tmp_path)
        return tmp_path

    def _release_temp_file(self, tmp_path: str) -> None:
        """Delete a temporary file and forget it."""
        if tmp_path in self._temp_files:
            self._temp_files.remove(tmp_path)
        try:
            os.remove(tmp_path)
        except OSError:
            pass

    @staticmethod
    def _normalize_gene(gene_symbol: str) -> str:
        """Normalize a gene symbol for family matching (lowercase, alphanumeric only)."""
        return re.sub(r"[^a-z0-9]", "", gene_symbol.lower())

    def _risk_tier(self, gene_symbol: str) -> str:
        """Return 'critical', 'high', or 'standard' for a gene symbol."""
        normalized = self._normalize_gene(gene_symbol)
        if any(normalized.startswith(family) for family in CRITICAL_FAMILIES):
            return "critical"
        if any(normalized.startswith(family) for family in HIGH_FAMILIES):
            return "high"
        return "standard"

    def _mechanism(self, gene_symbol: str) -> str:
        """Return the resistance mechanism group for a gene symbol."""
        normalized = self._normalize_gene(gene_symbol)
        for group, families in MECHANISM_FAMILIES.items():
            if any(normalized.startswith(family) for family in families):
                return group
        return "other_amr"

    def _get_latest_database(self) -> Optional[str]:
        """Return the path of the newest bundled database folder."""
        db_root = os.path.join(self.module_dir, "data", "amrfinder_db")
        if not os.path.exists(db_root):
            self.logger.warning(f"Database root directory not found: {db_root}")
            return None
        candidates = [
            item for item in os.listdir(db_root)
            if os.path.isdir(os.path.join(db_root, item)) and item.startswith("20")
        ]
        if not candidates:
            self.logger.warning("No database folder starting with '20' found.")
            return None
        latest_path = os.path.join(db_root, sorted(candidates)[-1])
        self.logger.info(f"Using database: {latest_path}")
        return latest_path

    def _get_database_version(self) -> str:
        """Return the database version string."""
        if not self.bundled_database:
            return "Unknown"
        version_file = os.path.join(self.bundled_database, "version.txt")
        if os.path.exists(version_file):
            with open(version_file, "r") as f:
                return f.read().strip()
        return os.path.basename(self.bundled_database)

    def update_database(self, force: bool = False) -> bool:
        """Update the bundled AMRFinderPlus database."""
        if not os.path.exists(self.bundled_update):
            self.logger.error(f"amrfinder_update not found at {self.bundled_update}")
            return False
        if not os.access(self.bundled_update, os.X_OK):
            os.chmod(self.bundled_update, 0o755)

        db_dir = os.path.join(self.module_dir, "data", "amrfinder_db")
        os.makedirs(db_dir, exist_ok=True)

        if force:
            self.logger.info("Forcing full database update - removing old folders...")
            for item in os.listdir(db_dir):
                full_path = os.path.join(db_dir, item)
                if os.path.isdir(full_path) and item.startswith("20"):
                    self.logger.info(f"  Removing {item}")
                    shutil.rmtree(full_path)

        self.logger.info("Updating AMRfinderPlus database...")
        try:
            subprocess.run(
                [self.bundled_update, "--database", db_dir],
                capture_output=True, text=True, check=True,
            )
            self.logger.info("Database update completed successfully.")
            self.bundled_database = self._get_latest_database()
            if self.bundled_database:
                self.metadata["database_version"] = self._get_database_version()
                return True
            self.logger.error("Database update succeeded but no database folder found.")
            return False
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Database update failed: {e}")
            self.logger.error(f"STDERR: {e.stderr}")
            return False

    def check_amrfinder_installed(self) -> bool:
        """Verify the bundled AMRFinderPlus binary and database are usable."""
        if not os.path.exists(self.bundled_amrfinder):
            self.logger.error(f"Bundled AMRfinderPlus not found at: {self.bundled_amrfinder}")
            return False
        if not os.access(self.bundled_amrfinder, os.X_OK):
            os.chmod(self.bundled_amrfinder, 0o755)

        try:
            result = subprocess.run(
                [self.bundled_amrfinder, "--version"],
                capture_output=True, text=True, check=True,
            )
            self.metadata["amrfinder_version"] = result.stdout.strip()
            self.logger.info(f"AMRFinderPlus version: {self.metadata['amrfinder_version']}")
        except (subprocess.CalledProcessError, FileNotFoundError) as e:
            self.logger.error(f"AMRFinderPlus check failed: {e}")
            return False

        if self.bundled_database and os.path.exists(self.bundled_database):
            self.logger.info(f"Database found: {self.bundled_database} "
                             f"(version: {self.metadata['database_version']})")
            return True
        self.logger.warning("Bundled database not found. Run with --update-db to download it.")
        return False

    def run_amrfinder_single_genome(self, genome_file: str, output_dir: str,
                                    min_identity: float = None, min_coverage: float = None,
                                    report_mutations: bool = True,
                                    organism: Optional[str] = None) -> Dict[str, Any]:
        """Run AMRFinderPlus on one genome and write its two output files."""
        genome_name = Path(genome_file).stem
        if genome_name.endswith((".fna", ".fasta", ".fa", ".faa", ".fn")):
            genome_name = Path(genome_name).stem
        merged_raw_file = os.path.join(output_dir, f"{genome_name}_amrfinder_raw.tsv")

        tmp_input = None
        try:
            if genome_file.endswith(".gz"):
                tmp_input = self._decompress_gzip(genome_file)
                analysis_input = tmp_input
            else:
                analysis_input = genome_file

            with tempfile.TemporaryDirectory() as temp_dir:
                amr_output_file = os.path.join(temp_dir, f"{genome_name}_amrfinder.txt")
                mut_file = os.path.join(temp_dir, f"{genome_name}_mutations.tsv") if report_mutations else None

                cmd = [
                    self.bundled_amrfinder,
                    "-n", analysis_input,
                    "--output", amr_output_file,
                    "--threads", str(self.per_job_threads),
                ]
                if organism:
                    cmd.extend(["--organism", organism])
                if self.bundled_database and os.path.exists(self.bundled_database):
                    cmd.extend(["--database", self.bundled_database])
                if min_identity is not None:
                    cmd.extend(["--ident_min", str(min_identity)])
                if min_coverage is not None:
                    cmd.extend(["--coverage_min", str(min_coverage)])
                if report_mutations:
                    cmd.extend(["--mutation_all", mut_file])

                self.logger.info(f"Running AMRFinderPlus: {genome_name} "
                                 f"({self.per_job_threads} thread(s))")
                self.logger.debug(f"Command: {' '.join(cmd)}")

                try:
                    subprocess.run(cmd, capture_output=True, text=True, check=True)
                except subprocess.CalledProcessError as e:
                    self.logger.error(f"AMRFinderPlus failed for {genome_name}")
                    self.logger.error(f"STDERR: {e.stderr}")
                    return {
                        "genome": genome_name,
                        "output_file": merged_raw_file,
                        "hits": [],
                        "hit_count": 0,
                        "mutations": [],
                        "mutation_count": 0,
                        "status": "failed",
                        "error": e.stderr,
                    }

                hits = self._parse_amrfinder_output(amr_output_file)
                mutations = (
                    self._parse_amrfinder_output(mut_file)
                    if mut_file and os.path.exists(mut_file) else []
                )
                self._write_merged_raw_tsv(amr_output_file, mut_file, merged_raw_file)
                self._create_amrfinder_html_report(genome_name, hits, mutations, output_dir)

                return {
                    "genome": genome_name,
                    "output_file": merged_raw_file,
                    "hits": hits,
                    "hit_count": len(hits),
                    "mutations": mutations,
                    "mutation_count": len(mutations),
                    "status": "success",
                }
        finally:
            if tmp_input:
                self._release_temp_file(tmp_input)

    def _write_merged_raw_tsv(self, amr_file: str, mut_file: Optional[str], output_file: str):
        """Merge AMRFinderPlus AMR and mutation outputs into one TSV with a Source column."""
        amr_lines_seen = set()
        with open(output_file, "w") as out:
            if amr_file and os.path.exists(amr_file):
                with open(amr_file, "r") as f:
                    amr_lines = f.readlines()
                if amr_lines:
                    out.write("Source\t" + amr_lines[0])
                    for line in amr_lines[1:]:
                        if not line.strip():
                            continue
                        amr_lines_seen.add(line.rstrip("\n"))
                        out.write("AMR\t" + line)
            if mut_file and os.path.exists(mut_file):
                with open(mut_file, "r") as f:
                    mut_lines = f.readlines()
                for line in mut_lines[1:]:
                    if not line.strip():
                        continue
                    if line.rstrip("\n") in amr_lines_seen:
                        continue
                    out.write("MUTATION\t" + line)

    def _parse_amrfinder_output(self, amrfinder_file: str) -> List[Dict]:
        """Parse an AMRFinderPlus tabular output file into hit dictionaries."""
        hits = []
        if not amrfinder_file or not os.path.exists(amrfinder_file):
            return hits
        try:
            with open(amrfinder_file, "r") as f:
                lines = f.readlines()
            if not lines or len(lines) < 2:
                return hits

            headers = lines[0].strip().split("\t")
            for line_num, line in enumerate(lines[1:], 2):
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(headers):
                    self.logger.warning(
                        f"Line {line_num} has {len(parts)} fields, expected {len(headers)}"
                    )
                    continue
                hit = dict(zip(headers, parts))
                hits.append({
                    "protein_id": hit.get("Protein id", ""),
                    "contig_id": hit.get("Contig id", ""),
                    "start": hit.get("Start", ""),
                    "stop": hit.get("Stop", ""),
                    "strand": hit.get("Strand", ""),
                    "gene_symbol": hit.get("Element symbol", ""),
                    "sequence_name": hit.get("Element name", ""),
                    "scope": hit.get("Scope", ""),
                    "element_type": hit.get("Type", ""),
                    "element_subtype": hit.get("Subtype", ""),
                    "class": hit.get("Class", ""),
                    "subclass": hit.get("Subclass", ""),
                    "method": hit.get("Method", ""),
                    "target_length": hit.get("Target length", ""),
                    "ref_length": hit.get("Reference sequence length", ""),
                    "coverage": hit.get("% Coverage of reference", "").replace("%", ""),
                    "identity": hit.get("% Identity to reference", "").replace("%", ""),
                    "alignment_length": hit.get("Alignment length", ""),
                    "accession": hit.get("Closest reference accession", ""),
                    "closest_name": hit.get("Closest reference name", ""),
                    "hmm_id": hit.get("HMM accession", ""),
                    "hmm_description": hit.get("HMM description", ""),
                })
        except Exception as e:
            self.logger.error(f"Error parsing {amrfinder_file}: {e}")
        self.logger.info(f"Parsed {len(hits)} rows from {amrfinder_file}")
        return hits

    def _analyze_amr_results(self, hits: List[Dict]) -> Dict[str, Any]:
        """Summarize risk tiers, resistance classes, and mechanisms for one genome."""
        analysis = {
            "total_genes": len(hits),
            "resistance_classes": {},
            "high_risk_list": [],
            "critical_risk_list": [],
            "mechanisms": defaultdict(list),
        }
        for hit in hits:
            gene = hit.get("gene_symbol", "")
            if not gene:
                continue
            tier = self._risk_tier(gene)
            if tier == "critical" and gene not in analysis["critical_risk_list"]:
                analysis["critical_risk_list"].append(gene)
            elif tier == "high" and gene not in analysis["high_risk_list"]:
                analysis["high_risk_list"].append(gene)
            analysis["mechanisms"][self._mechanism(gene)].append(gene)
            resistance_class = hit.get("class", "")
            if resistance_class:
                analysis["resistance_classes"].setdefault(resistance_class, [])
                if gene not in analysis["resistance_classes"][resistance_class]:
                    analysis["resistance_classes"][resistance_class].append(gene)
        return analysis

    def _create_amrfinder_html_report(self, genome_name: str, hits: List[Dict],
                                      mutations: List[Dict], output_dir: str):
        """Write the per-genome HTML report combining AMR genes and mutations."""
        analysis = self._analyze_amr_results(hits)
        critical_list = analysis["critical_risk_list"]
        high_list = analysis["high_risk_list"]

        critical_banner = ""
        if critical_list:
            badges = "".join(f'<span class="risk-badge">{gene}</span>' for gene in critical_list)
            critical_banner = f"""
        <div class="report-section" style="border-left: 4px solid #b91c1c; background: #fef2f2;">
            <h2 style="color: #b91c1c; border-bottom: 2px solid #b91c1c;">Critical Risk: Carbapenemase Genes Detected</h2>
            <p><strong>{len(critical_list)} carbapenemase family gene(s) found:</strong></p>
            <div style="margin: 10px 0;">{badges}</div>
            <p class="note">Carbapenemase genes confer resistance to last-resort beta-lactam antibiotics.
            Correlate with phenotypic susceptibility and infection control measures.</p>
        </div>
"""

        high_banner = ""
        if high_list and not critical_list:
            badges = "".join(f'<span class="warning-badge">{gene}</span>' for gene in high_list)
            high_banner = f"""
        <div class="report-section" style="border-left: 4px solid #b45309; background: #fffbeb;">
            <h2 style="color: #b45309; border-bottom: 2px solid #b45309;">High-Risk Resistance Genes Detected</h2>
            <p><strong>{len(high_list)} ESBL/AmpC/qnr family gene(s) found:</strong></p>
            <div style="margin: 10px 0;">{badges}</div>
        </div>
"""

        amr_rows = ""
        for hit in hits:
            gene = hit.get("gene_symbol", "")
            tier = self._risk_tier(gene)
            row_class = ' class="critical"' if tier == "critical" else ' class="high-risk"' if tier == "high" else ""
            amr_rows += f"""
                    <tr{row_class}>
                        <td><strong>{gene}</strong></td>
                        <td class="product-cell">{hit.get('sequence_name', '')}</td>
                        <td>{hit.get('class', '')}</td>
                        <td>{hit.get('subclass', '')}</td>
                        <td>{hit.get('coverage', '')}%</td>
                        <td>{hit.get('identity', '')}%</td>
                        <td>{hit.get('scope', '')}</td>
                    </tr>
"""

        if amr_rows:
            amr_section = f"""
        <div class="report-section">
            <h2>Detailed AMR Genes Detected</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead>
                        <tr>
                            <th>Gene Symbol</th><th>Sequence Name</th><th>Class</th>
                            <th>Subclass</th><th>Coverage</th><th>Identity</th><th>Scope</th>
                        </tr>
                    </thead>
                    <tbody>{amr_rows}
                    </tbody>
                </table>
            </div>
        </div>
"""
        else:
            amr_section = """
        <div class="report-section">
            <h2>No AMR Genes Detected</h2>
            <p>No antimicrobial resistance genes were detected in this genome.</p>
        </div>
"""

        mutation_rows = ""
        for m in mutations:
            mutation_rows += f"""
                    <tr>
                        <td><strong>{m.get('gene_symbol', '')}</strong></td>
                        <td class="product-cell">{m.get('sequence_name', '')}</td>
                        <td>{m.get('class', '')}</td>
                        <td>{m.get('subclass', '')}</td>
                        <td>{m.get('contig_id', '')}</td>
                        <td>{m.get('start', '')}</td>
                        <td>{m.get('stop', '')}</td>
                        <td>{m.get('coverage', '')}</td>
                        <td>{m.get('identity', '')}</td>
                    </tr>
"""

        mutations_section = ""
        if mutation_rows:
            mutations_section = f"""
        <div class="report-section">
            <h2>Point Mutations Detected</h2>
            <p>All point mutations reported by AMRFinderPlus, including synonymous variants.</p>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead>
                        <tr>
                            <th>Gene Symbol</th><th>Mutation</th><th>Class</th><th>Subclass</th>
                            <th>Contig</th><th>Start</th><th>Stop</th><th>Coverage (%)</th><th>Identity (%)</th>
                        </tr>
                    </thead>
                    <tbody>{mutation_rows}
                    </tbody>
                </table>
            </div>
        </div>
"""

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - AMR Report - {genome_name}</title>
    <style>{REPORT_CSS}</style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>AMR Report - {genome_name}</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        {critical_banner}
        {high_banner}

        <div class="report-section">
            <h2>Sample Information</h2>
            <p><strong>Genome:</strong> {genome_name}</p>
            <p><strong>AMRFinderPlus:</strong> {self.metadata['amrfinder_version']}</p>
            <p><strong>Database:</strong> {self.metadata['database_version']}</p>
            <p><strong>Analysis Date:</strong> {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
        </div>

        <div class="report-section">
            <h2>AMR Summary</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Total AMR Genes</div><div class="metric-value">{analysis['total_genes']}</div></div>
                <div class="metric-card"><div class="metric-label">High-Risk Genes</div><div class="metric-value">{len(high_list)}</div></div>
                <div class="metric-card"><div class="metric-label">Critical (Carbapenemase)</div><div class="metric-value" style="color: #b91c1c;">{len(critical_list)}</div></div>
                <div class="metric-card"><div class="metric-label">Point Mutations</div><div class="metric-value">{len(mutations)}</div></div>
            </div>
        </div>

        {amr_section}
        {mutations_section}

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - AMRfinderPlus Analysis Module</p>
            <p>Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
    </div>
{QUOTE_SCRIPT}
</body>
</html>"""

        html_file = os.path.join(output_dir, f"{genome_name}_amrfinder_report.html")
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        self.logger.info(f"AMR HTML report generated: {html_file}")

    def create_amr_summary(self, all_results: Dict[str, Any], output_base: str):
        """Write batch-level AMR summaries in TSV, HTML, and JSON formats."""
        self.logger.info("Creating AMR summary files...")

        summary_file = os.path.join(output_base, "amrfinder_summary.tsv")
        with open(summary_file, "w", encoding="utf-8") as f:
            f.write("Genome\tGene_Symbol\tSequence_Name\tClass\tSubclass\tCoverage\tIdentity\tScope\tElement_Type\tAccession\tContig\tStart\tStop\n")
            for genome_name, result in all_results.items():
                for hit in result["hits"]:
                    row = [
                        genome_name, hit.get("gene_symbol", ""), hit.get("sequence_name", ""),
                        hit.get("class", ""), hit.get("subclass", ""), hit.get("coverage", ""),
                        hit.get("identity", ""), hit.get("scope", ""), hit.get("element_type", ""),
                        hit.get("accession", ""), hit.get("contig_id", ""),
                        hit.get("start", ""), hit.get("stop", ""),
                    ]
                    f.write("\t".join(str(x) for x in row) + "\n")
        self.logger.info(f"AMR summary created: {summary_file}")

        stats_file = os.path.join(output_base, "amrfinder_statistics_summary.tsv")
        with open(stats_file, "w", encoding="utf-8") as f:
            f.write("Genome\tTotal_AMR_Genes\tHigh_Risk_Genes\tCritical_Risk_Genes\tResistance_Classes\tGene_List\n")
            for genome_name, result in all_results.items():
                genes = sorted({hit.get("gene_symbol", "") for hit in result["hits"] if hit.get("gene_symbol")})
                high_count = sum(1 for g in genes if self._risk_tier(g) == "high")
                critical_count = sum(1 for g in genes if self._risk_tier(g) == "critical")
                classes = sorted({hit.get("class", "") for hit in result["hits"] if hit.get("class")})
                f.write(f"{genome_name}\t{result['hit_count']}\t{high_count}\t{critical_count}\t"
                        f"{','.join(classes)}\t{','.join(genes)}\n")
        self.logger.info(f"AMR statistics summary created: {stats_file}")

        self._create_summary_html_report(all_results, output_base)
        self._create_json_summaries(all_results, output_base)

    def _create_json_summaries(self, all_results: Dict[str, Any], output_base: str):
        """Write the AMR JSON summary and master JSON summary."""
        all_hits = []
        for genome_name, result in all_results.items():
            for hit in result["hits"]:
                hit_with_genome = hit.copy()
                hit_with_genome["genome"] = genome_name
                hit_with_genome["risk_tier"] = self._risk_tier(hit.get("gene_symbol", ""))
                all_hits.append(hit_with_genome)

        gene_frequency: Dict[str, Dict] = {}
        for hit in all_hits:
            gene = hit.get("gene_symbol", "")
            if not gene:
                continue
            entry = gene_frequency.setdefault(gene, {"count": 0, "genomes": set(), "risk_tier": hit["risk_tier"]})
            entry["count"] += 1
            entry["genomes"].add(hit["genome"])
        for entry in gene_frequency.values():
            entry["genomes"] = sorted(entry["genomes"])

        summary_by_genome = {}
        for genome_name, result in all_results.items():
            genes = sorted({hit.get("gene_symbol", "") for hit in result["hits"] if hit.get("gene_symbol")})
            summary_by_genome[genome_name] = {
                "total_hits": result["hit_count"],
                "genes": genes,
                "critical_genes": [g for g in genes if self._risk_tier(g) == "critical"],
                "high_risk_genes": [g for g in genes if self._risk_tier(g) == "high"],
                "status": result["status"],
            }

        critical_genes_found = sorted(g for g in gene_frequency if self._risk_tier(g) == "critical")
        high_genes_found = sorted(g for g in gene_frequency if self._risk_tier(g) == "high")

        json_summary = {
            "metadata": {
                "tool": self.metadata["tool_name"],
                "version": self.metadata["version"],
                "amrfinder_version": self.metadata["amrfinder_version"],
                "database_version": self.metadata["database_version"],
                "analysis_date": self.metadata["analysis_date"],
                "total_hits": len(all_hits),
                "total_genomes": len(all_results),
                "unique_genes": len(gene_frequency),
                "critical_risk_genes_found": critical_genes_found,
                "high_risk_genes_found": high_genes_found,
            },
            "gene_frequency": gene_frequency,
            "summary_by_genome": summary_by_genome,
            "hits": all_hits,
        }
        json_file = os.path.join(output_base, "amrfinder_summary.json")
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(json_summary, f, indent=2, default=str)
        self.logger.info(f"JSON summary created: {json_file}")

        master_summary = {
            "metadata": {
                "tool": self.metadata["tool_name"],
                "version": self.metadata["version"],
                "database_version": self.metadata["database_version"],
                "analysis_date": self.metadata["analysis_date"],
                "total_genomes": len(all_results),
                "critical_families": CRITICAL_FAMILIES,
                "high_risk_families": HIGH_FAMILIES,
            },
            "genome_summaries": summary_by_genome,
            "critical_findings": {
                "genomes_with_critical": [
                    {"genome": g, "critical_genes": s["critical_genes"]}
                    for g, s in summary_by_genome.items() if s["critical_genes"]
                ],
            },
            "cross_genome_patterns": {
                "total_genes_found": len(gene_frequency),
                "genomes_with_critical_risk": sum(1 for s in summary_by_genome.values() if s["critical_genes"]),
                "genomes_with_high_risk": sum(1 for s in summary_by_genome.values() if s["high_risk_genes"]),
                "gene_frequency": gene_frequency,
                "risk_gene_distribution": {
                    "critical_families_found": len(critical_genes_found),
                    "high_risk_families_found": len(high_genes_found),
                    "standard_genes_found": len(gene_frequency) - len(critical_genes_found) - len(high_genes_found),
                },
            },
        }
        master_file = os.path.join(output_base, "amrfinder_master_summary.json")
        with open(master_file, "w", encoding="utf-8") as f:
            json.dump(master_summary, f, indent=2, default=str)
        self.logger.info(f"Master JSON summary created: {master_file}")

    def _create_summary_html_report(self, all_results: Dict[str, Any], output_base: str):
        """Write the batch-level HTML summary report."""
        genes_per_genome: Dict[str, set] = {name: set() for name in all_results}
        gene_frequency: Dict[str, set] = {}
        critical_genomes = 0
        total_hits = 0
        for genome_name, result in all_results.items():
            total_hits += result["hit_count"]
            for hit in result["hits"]:
                gene = hit.get("gene_symbol", "")
                if not gene:
                    continue
                genes_per_genome[genome_name].add(gene)
                gene_frequency.setdefault(gene, set()).add(genome_name)
            if any(self._risk_tier(g) == "critical" for g in genes_per_genome[genome_name]):
                critical_genomes += 1

        genome_rows = ""
        for genome in sorted(genes_per_genome):
            genes = genes_per_genome[genome]
            gene_list = ", ".join(sorted(genes)) if genes else "None"
            genome_rows += f"""
                    <tr>
                        <td><strong>{genome}</strong></td>
                        <td>{len(genes)}</td>
                        <td class="product-cell">{gene_list}</td>
                    </tr>
"""

        frequency_rows = ""
        for gene, genomes in sorted(gene_frequency.items(), key=lambda x: len(x[1]), reverse=True):
            tier = self._risk_tier(gene)
            row_class = ' class="critical"' if tier == "critical" else ' class="high-risk"' if tier == "high" else ""
            frequency_rows += f"""
                    <tr{row_class}>
                        <td><strong>{gene}</strong></td>
                        <td>{len(genomes)}</td>
                        <td class="product-cell">{', '.join(sorted(genomes))}</td>
                    </tr>
"""

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - Batch AMR Summary Report</title>
    <style>{REPORT_CSS}</style>
</head>
<body>
    <div class="container" style="max-width: 1800px;">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>Batch AMR Summary Report</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        <div class="report-section">
            <h2>Batch AMR Summary</h2>
            <div class="stats-grid">
                <div class="stat-card"><div class="stat-value">{total_hits}</div><div class="stat-label">TOTAL HITS</div></div>
                <div class="stat-card"><div class="stat-value">{len(all_results)}</div><div class="stat-label">GENOMES ANALYZED</div></div>
                <div class="stat-card"><div class="stat-value">{len(gene_frequency)}</div><div class="stat-label">UNIQUE GENES</div></div>
                <div class="stat-card"><div class="stat-value" style="color: #b91c1c;">{critical_genomes}</div><div class="stat-label">GENOMES WITH CARBAPENEMASES</div></div>
            </div>
        </div>

        <div class="report-section">
            <h2>Genes by Genome</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Genome</th><th>Gene Count</th><th>Genes Detected</th></tr></thead>
                    <tbody>{genome_rows}
                    </tbody>
                </table>
            </div>
        </div>

        <div class="report-section">
            <h2>Gene Frequency</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Gene</th><th>Frequency</th><th>Genomes</th></tr></thead>
                    <tbody>{frequency_rows}
                    </tbody>
                </table>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - Batch AMRfinderPlus Analysis Summary</p>
            <p>Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
    </div>
{QUOTE_SCRIPT}
</body>
</html>"""

        html_file = os.path.join(output_base, "amrfinder_summary_report.html")
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        self.logger.info(f"Summary HTML report created: {html_file}")

    def process_single_genome(self, genome_file: str, output_base: str,
                              min_identity: float = None, min_coverage: float = None,
                              report_mutations: bool = True,
                              organism: Optional[str] = None) -> Dict[str, Any]:
        """Process one genome into its own results subdirectory."""
        genome_name = Path(genome_file).stem
        if genome_name.endswith((".fna", ".fasta", ".fa", ".faa", ".fn")):
            genome_name = Path(genome_name).stem
        results_dir = os.path.join(output_base, genome_name)
        self.logger.info(f"=== PROCESSING GENOME: {genome_name} ===")
        os.makedirs(results_dir, exist_ok=True)
        result = self.run_amrfinder_single_genome(
            genome_file, results_dir,
            min_identity=min_identity, min_coverage=min_coverage,
            report_mutations=report_mutations, organism=organism,
        )
        self.logger.info(f"{genome_name}: {result['hit_count']} AMR hits, "
                         f"{result.get('mutation_count', 0)} mutations, status={result['status']}")
        return result

    def process_multiple_genomes(self, genome_pattern: str, output_base: str = "amrfinder_results",
                                 min_identity: float = None, min_coverage: float = None,
                                 report_mutations: bool = True,
                                 organism: Optional[str] = None) -> Dict[str, Any]:
        """Process all genomes matching a pattern using a thread pool."""
        if not self.check_amrfinder_installed():
            raise RuntimeError("Bundled AMRfinderPlus is not properly installed")

        fasta_patterns = [
            genome_pattern,
            f"{genome_pattern}.fasta", f"{genome_pattern}.fa", f"{genome_pattern}.fna", f"{genome_pattern}.faa",
            f"{genome_pattern}.fna.gz", f"{genome_pattern}.fasta.gz", f"{genome_pattern}.fa.gz",
        ]
        genome_files = []
        for pattern in fasta_patterns:
            genome_files.extend(glob.glob(pattern))
        genome_files = sorted(set(genome_files))

        if not genome_files:
            raise FileNotFoundError(f"No FASTA files found matching pattern: {genome_pattern}")

        self.logger.info(f"Found {len(genome_files)} genomes: {[Path(f).name for f in genome_files]}")
        os.makedirs(output_base, exist_ok=True)

        ram_limit = max(1, int(self.available_ram // 2))
        max_concurrent = max(1, min(len(genome_files), max(1, self.cpus // 2), ram_limit))
        self.per_job_threads = max(1, self.cpus // max_concurrent)
        self.logger.info(f"Using {max_concurrent} concurrent job(s), {self.per_job_threads} thread(s) each "
                         f"({self.cpus} CPU cores total)")

        all_results = {}
        with ThreadPoolExecutor(max_workers=max_concurrent) as executor:
            future_to_genome = {
                executor.submit(
                    self.process_single_genome, genome, output_base,
                    min_identity, min_coverage, report_mutations, organism,
                ): genome
                for genome in genome_files
            }
            for future in as_completed(future_to_genome):
                genome = future_to_genome[future]
                try:
                    result = future.result()
                    all_results[result["genome"]] = result
                except Exception as e:
                    self.logger.error(f"FAILED: {genome} - {e}")
                    name = Path(genome).stem
                    all_results[name] = {
                        "genome": name, "hits": [], "hit_count": 0,
                        "mutations": [], "mutation_count": 0, "status": "failed", "error": str(e),
                    }

        self.create_amr_summary(all_results, output_base)
        self.create_mutation_summary(all_results, output_base)

        self.logger.info("=== AMR ANALYSIS COMPLETE ===")
        self.logger.info(f"Processed {len(all_results)} genomes. Results saved to: {output_base}")
        return all_results

    def create_mutation_summary(self, all_results: Dict[str, Any], output_base: str):
        """Write batch-level mutation summaries."""
        all_mutations = []
        genome_mutation_counts = {}
        for genome_name, result in all_results.items():
            mutations = result.get("mutations", []) or []
            genome_mutation_counts[genome_name] = len(mutations)
            for m in mutations:
                m_copy = m.copy()
                m_copy["genome"] = genome_name
                all_mutations.append(m_copy)

        if not all_mutations:
            self.logger.info("No mutations found in any genome; skipping mutation summaries.")
            return

        tsv_file = os.path.join(output_base, "mutation_summary.tsv")
        with open(tsv_file, "w", encoding="utf-8") as f:
            fieldnames = ["genome", "gene_symbol", "sequence_name", "class", "subclass",
                          "contig_id", "start", "stop", "strand", "coverage", "identity", "accession"]
            f.write("\t".join(fieldnames) + "\n")
            for m in all_mutations:
                row = [m.get(field, "") for field in fieldnames]
                f.write("\t".join(str(x) for x in row) + "\n")
        self.logger.info(f"Mutation TSV created: {tsv_file}")

        self._create_mutation_summary_html(all_mutations, genome_mutation_counts, output_base)
        self._create_mutation_json_summary(all_mutations, genome_mutation_counts, output_base)

    def _create_mutation_summary_html(self, all_mutations: List[Dict],
                                      genome_counts: Dict[str, int], output_base: str):
        """Write the mutation batch HTML summary."""
        gene_freq: Dict[str, Dict] = {}
        for m in all_mutations:
            gene = m.get("gene_symbol", "unknown")
            mutation = m.get("sequence_name", "")
            key = f"{gene} | {mutation}" if mutation else gene
            entry = gene_freq.setdefault(key, {
                "count": 0, "genomes": set(), "gene": gene, "mutation": mutation,
                "class": m.get("class", ""), "subclass": m.get("subclass", ""),
            })
            entry["count"] += 1
            entry["genomes"].add(m.get("genome", ""))

        rows = ""
        for item in sorted(gene_freq.values(), key=lambda x: x["count"], reverse=True):
            rows += f"""
                    <tr>
                        <td><strong>{item['gene']}</strong></td>
                        <td class="product-cell">{item['mutation']}</td>
                        <td>{item['count']}</td>
                        <td class="product-cell">{', '.join(sorted(item['genomes']))}</td>
                        <td>{item['class']}</td>
                        <td>{item['subclass']}</td>
                    </tr>
"""

        genomes_with_mutations = sum(1 for c in genome_counts.values() if c > 0)
        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - Mutation Batch Summary</title>
    <style>{REPORT_CSS}</style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>Mutation Batch Summary</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        <div class="report-section">
            <h2>Mutation Summary Across All Genomes</h2>
            <p>Genomes with mutations: {genomes_with_mutations} / {len(genome_counts)}</p>
            <p>Total mutation events: {len(all_mutations)}</p>
        </div>

        <div class="report-section">
            <h2>Mutation Frequency by Gene</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead>
                        <tr><th>Gene</th><th>Mutation</th><th>Count</th><th>Genomes</th><th>Class</th><th>Subclass</th></tr>
                    </thead>
                    <tbody>{rows}
                    </tbody>
                </table>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - Mutation Batch Summary</p>
            <p>Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
    </div>
{QUOTE_SCRIPT}
</body>
</html>"""
        out_file = os.path.join(output_base, "mutation_summary.html")
        with open(out_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        self.logger.info(f"Mutation HTML summary created: {out_file}")

    def _create_mutation_json_summary(self, all_mutations: List[Dict],
                                      genome_counts: Dict[str, int], output_base: str):
        """Write the mutation master JSON summary."""
        gene_mutation_map: Dict[str, Dict] = defaultdict(
            lambda: {"count": 0, "genomes": set(), "details": []}
        )
        for m in all_mutations:
            gene = m.get("gene_symbol", "unknown")
            mutation = m.get("sequence_name", "")
            key = f"{gene} | {mutation}" if mutation else gene
            entry = gene_mutation_map[key]
            entry["count"] += 1
            entry["genomes"].add(m.get("genome", ""))
            entry["details"].append({
                "genome": m.get("genome"), "gene": gene, "mutation": mutation,
                "class": m.get("class"), "subclass": m.get("subclass"),
                "contig": m.get("contig_id"), "start": m.get("start"), "stop": m.get("stop"),
            })
        for entry in gene_mutation_map.values():
            entry["genomes"] = sorted(entry["genomes"])

        master_json = {
            "metadata": {
                "tool": f"{self.metadata['tool_name']} - Mutations",
                "version": self.metadata["version"],
                "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                "total_genomes_analyzed": len(genome_counts),
                "total_mutations_detected": len(all_mutations),
            },
            "genome_summary": {
                genome: {"total_mutations": count} for genome, count in genome_counts.items()
            },
            "mutation_frequency": {
                key: {"count": v["count"], "genomes": v["genomes"]}
                for key, v in gene_mutation_map.items()
            },
            "all_mutations": all_mutations,
        }
        json_file = os.path.join(output_base, "mutation_master_summary.json")
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(master_json, f, indent=2, default=str)
        self.logger.info(f"Mutation master JSON created: {json_file}")


def main():
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Enteroscope AMRfinderPlus Analysis - antimicrobial resistance genes and point mutations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run on all genome FASTA files
  python amr_module.py "*.fna"

  # Run with custom identity and coverage thresholds
  python amr_module.py "*.fna" --min-identity 0.95 --min-coverage 0.9

  # Set the AMRFinderPlus organism (omit for generic mode)
  python amr_module.py "*.fna" --organism Enterobacterales

  # Skip mutation reporting (mutations are reported by default)
  python amr_module.py "*.fna" --skip-mutations

  # Update the database to the latest version
  python amr_module.py --update-db

  # Force complete database update (overwrites existing folders)
  python amr_module.py --force-update

  # Show current database version
  python amr_module.py --db-version

PER-GENOME OUTPUTS (2 files each):
  - {genome}_amrfinder_report.html   (AMR genes + point mutations combined)
  - {genome}_amrfinder_raw.tsv       (Source column: AMR / MUTATION)

Risk tiers: carbapenemase families (blaKPC, blaNDM, blaVIM, blaIMP, blaOXA-48-like,
blaGES, etc.) are critical; ESBL/AmpC and qnr families are high risk.
        """,
    )
    parser.add_argument("pattern", nargs="?", help="File pattern for genomes (e.g., '*.fasta', 'genomes/*.fna')")
    parser.add_argument("--cpus", "-c", type=int, default=None, help="Number of CPU cores to use (default: all available)")
    parser.add_argument("--output", "-o", default="amrfinder_results", help="Output directory (default: amrfinder_results)")
    parser.add_argument("--min-identity", type=float, default=None, help="Minimum identity (0..1) for hits")
    parser.add_argument("--min-coverage", type=float, default=None, help="Minimum coverage of reference (0..1)")
    parser.add_argument("--organism", default=None,
                        help="AMRFinderPlus organism (e.g., Enterobacterales, Escherichia_coli); omitted = generic mode")
    parser.add_argument("--skip-mutations", action="store_true", help="Skip point mutation reporting")
    parser.add_argument("--update-db", action="store_true", help="Update AMRfinderPlus database (incremental) and exit")
    parser.add_argument("--force-update", action="store_true", help="Force complete database update and exit")
    parser.add_argument("--db-version", action="store_true", help="Show current database version and exit")

    args = parser.parse_args()

    if args.update_db or args.force_update or args.db_version:
        executor = EnteroscopeAMRAnalyzer(cpus=args.cpus)
        if args.force_update:
            success = executor.update_database(force=True)
        elif args.update_db:
            success = executor.update_database(force=False)
        else:
            print(f"Database version: {executor.metadata['database_version']}")
            print(f"Database path: {executor.bundled_database or 'Not found'}")
            sys.exit(0)
        print("Database updated successfully." if success else "Database update failed.")
        sys.exit(0 if success else 1)

    if not args.pattern:
        parser.error("Provide a file pattern for genomes (or use --update-db / --force-update / --db-version)")

    executor = EnteroscopeAMRAnalyzer(cpus=args.cpus)

    try:
        results = executor.process_multiple_genomes(
            args.pattern, args.output,
            min_identity=args.min_identity,
            min_coverage=args.min_coverage,
            report_mutations=not args.skip_mutations,
            organism=args.organism,
        )
    except Exception as e:
        executor.logger.error(f"AMR analysis failed: {e}")
        sys.exit(1)

    total_hits = sum(r["hit_count"] for r in results.values())
    total_mutations = sum(r.get("mutation_count", 0) for r in results.values())
    critical_genes = set()
    high_genes = set()
    for result in results.values():
        for hit in result["hits"]:
            gene = hit.get("gene_symbol", "")
            tier = executor._risk_tier(gene)
            if tier == "critical":
                critical_genes.add(gene)
            elif tier == "high":
                high_genes.add(gene)

    print("\n" + "=" * 60)
    print("ENTEROSCOPE AMRfinderPlus - FINAL SUMMARY")
    print("=" * 60)
    print(f"Genomes processed: {len(results)}")
    print(f"Total AMR hits: {total_hits}")
    print(f"Total point mutations: {total_mutations}")
    print(f"Critical (carbapenemase) genes: {sorted(critical_genes) if critical_genes else 'None'}")
    print(f"High-risk genes: {sorted(high_genes) if high_genes else 'None'}")
    print(f"Results directory: {args.output}")
    if critical_genes:
        print("\nCRITICAL ALERT: Carbapenemase genes detected - correlate with phenotypic susceptibility.")


if __name__ == "__main__":
    main()
