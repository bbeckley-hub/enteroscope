#!/usr/bin/env python3
"""
Enteroscope ABRicate Module - antimicrobial resistance and virulence analysis
with HTML, TSV, and JSON reporting.

Outputs per genome (2 files):
  - {genome}_comprehensive_abricate_report.html
  - abricate_raw.tsv                    (all databases merged)

Batch-level outputs:
  - {db}_abricate_summary.tsv           (per database)
  - {db}_summary_report.html            (per database)
  - abricate_master_summary.json        (master summary)

The analysis is intended for Enterobacter cloacae complex genomes. Carbapenemase
families are treated as critical, ESBL/AmpC/qnr families as high risk, and
virulence database hits are reported separately. Plain and gzip-compressed
(.gz) input files are supported.

Author: Brown Beckley <brownbeckley94@gmail.com>
Affiliation: University of Ghana Medical School - Department of Medical Biochemistry
Version: 1.2.0
"""

import argparse
import atexit
import glob
import gzip
import html as html_lib
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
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
        .present { background-color: #d1fae5; }
        .success { color: #15803d; font-weight: 600; }
        .failed { color: #b91c1c; font-weight: 600; }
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

DEFAULT_DATABASES = [
    "ncbi", "card", "resfinder", "vfdb", "argannot",
    "plasmidfinder", "megares", "bacmet2",
]

CRITICAL_FAMILIES = [
    "blakpc", "blandm", "blavim", "blaimp", "blaoxa48", "blaoxa181",
    "blages", "blasme", "blaimi", "blanmc", "blagim", "blasim", "blaspm", "blafri",
]

ESBL_FAMILIES = ["blactx", "blatem", "blashv", "blaoxa1"]
AMPC_FAMILIES = ["blaact", "blamir", "bladha", "blacmy", "blafox", "blaebc", "blaec"]
HIGH_FAMILIES = ESBL_FAMILIES + AMPC_FAMILIES + ["qnr"]

VIRULENCE_FAMILIES = [
    "ompa", "omp c", "omp f", "fli c", "fli d", "che a", "che w",
    "mot a", "mot b", "tol c", "acr a", "acr b", "sdia", "luxs", "aiua",
]
VIRULENCE_FAMILIES = [re.sub(r"[^a-z0-9]", "", item) for item in VIRULENCE_FAMILIES]
VIRULENCE_DATABASES = {"vfdb", "ecoli_vf"}


class EnteroscopeAbricateAnalyzer:
    """Run ABRicate on genomes and produce Enteroscope analysis reports."""

    def __init__(self, cpus: int = None, minid: int = 80, mincov: int = 80,
                 databases: Optional[List[str]] = None):
        """Initialize resources, thresholds, databases, and report metadata."""
        self.logger = self._setup_logging()
        self.available_ram = self._get_available_ram()
        self.cpus = self._calculate_optimal_cpus(cpus)
        self.minid = minid
        self.mincov = mincov
        self.required_databases = list(databases) if databases else list(DEFAULT_DATABASES)
        self.metadata = {
            "tool_name": "Enteroscope ABRicate",
            "version": "1.2.0",
            "authors": ["Brown Beckley"],
            "email": "brownbeckley94@gmail.com",
            "github": "https://github.com/bbeckley-hub",
            "affiliation": "University of Ghana Medical School - Department of Medical Biochemistry",
            "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "abricate_version": "Unknown",
        }
        self._temp_files: List[str] = []
        atexit.register(self._cleanup_temp_files)
        self.logger.info("Available RAM: %.1f GB", self.available_ram)
        self.logger.info("Using %d CPU core(s)", self.cpus)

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
            self.logger.warning("Could not detect RAM: %s", e)
            return 8.0

    def _calculate_optimal_cpus(self, user_cpus: int = None) -> int:
        """Return a bounded CPU count without exceeding the available cores."""
        if user_cpus is not None:
            return max(1, user_cpus)
        try:
            total_cores = psutil.cpu_count(logical=False) or os.cpu_count() or 2
        except Exception as e:
            self.logger.warning("Could not detect CPU cores: %s", e)
            return os.cpu_count() or 2
        return max(1, min(total_cores, 32))

    def _cleanup_temp_files(self) -> None:
        """Remove all remaining temporary files at process exit."""
        for tmp_path in list(self._temp_files):
            self._release_temp_file(tmp_path)

    def _decompress_gzip(self, gz_path: str) -> str:
        """Decompress a .gz file into a temporary plain-text file."""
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
    def _genome_name(genome_file: str) -> str:
        """Return a genome name without FASTA or gzip extensions."""
        name = Path(genome_file).name
        if name.endswith(".gz"):
            name = name[:-3]
        return Path(name).stem

    @staticmethod
    def _normalize_gene(gene_symbol: str) -> str:
        """Normalize a gene symbol for allele-aware family matching."""
        return re.sub(r"[^a-z0-9]", "", gene_symbol.lower())

    @staticmethod
    def _e(value: Any) -> str:
        """Escape a value for inclusion in HTML."""
        return html_lib.escape(str(value if value is not None else ""))

    def _risk_tier(self, gene_symbol: str) -> str:
        """Return critical, high, or standard for a gene symbol."""
        normalized = self._normalize_gene(gene_symbol)
        if any(normalized.startswith(family) for family in CRITICAL_FAMILIES):
            return "critical"
        if any(normalized.startswith(family) for family in HIGH_FAMILIES):
            return "high"
        return "standard"

    def _resistance_family(self, gene_symbol: str) -> str:
        """Return the named resistance family for a gene symbol."""
        normalized = self._normalize_gene(gene_symbol)
        if any(normalized.startswith(family) for family in CRITICAL_FAMILIES):
            return "CARBAPENEMASE"
        if any(normalized.startswith(family) for family in ESBL_FAMILIES):
            return "ESBL"
        if any(normalized.startswith(family) for family in AMPC_FAMILIES):
            return "AmpC"
        if normalized.startswith("qnr"):
            return "QNR"
        return "HIGH-RISK"

    def _is_virulence_hit(self, hit: Dict[str, Any]) -> bool:
        """Return whether a hit should be reported as a virulence finding."""
        database = hit.get("database", "")
        if database in VIRULENCE_DATABASES:
            return True
        normalized = self._normalize_gene(hit.get("gene", ""))
        return any(normalized.startswith(family) for family in VIRULENCE_FAMILIES)

    def _classify_resistance(self, product: str, gene: str = "", database: str = "") -> str:
        """Classify a hit into a broad resistance class."""
        if database in VIRULENCE_DATABASES or not product:
            return ""
        text = f"{gene} {product}".lower()
        if any(term in text for term in ["carbapenem", "blakpc", "blandm", "blavim", "blaimp", "blaoxa-48", "blages"]):
            return "Carbapenem resistance"
        if any(term in text for term in ["esbl", "ctx-m", "blactx"]):
            return "ESBL beta-lactam resistance"
        if any(term in text for term in ["ampc", "blaact", "blamir", "bladha", "blafox"]):
            return "AmpC beta-lactam resistance"
        if any(term in text for term in ["beta-lactam", "betalactam", "penicillin", "cephalosporin", "blatem", "blashv"]):
            return "Beta-lactam resistance"
        if any(term in text for term in ["aminoglycoside", "aac", "aad", "aph"]):
            return "Aminoglycoside resistance"
        if any(term in text for term in ["tetracycline", "tet("]):
            return "Tetracycline resistance"
        if any(term in text for term in ["macrolide", "erythromycin", "mph"]):
            return "Macrolide resistance"
        if any(term in text for term in ["fluoroquinolone", "quinolone", "qnr"]):
            return "Fluoroquinolone resistance"
        if any(term in text for term in ["glycopeptide", "vancomycin"]):
            return "Glycopeptide resistance"
        if any(term in text for term in ["sulfonamide", "sulph", "sulfa"]):
            return "Sulfonamide resistance"
        if any(term in text for term in ["trimethoprim", "dfr"]):
            return "Trimethoprim resistance"
        if any(term in text for term in ["phenicol", "chloramphenicol", "cat"]):
            return "Phenicol resistance"
        if any(term in text for term in ["efflux", "multidrug"]):
            return "Efflux pumps"
        return "Other resistance"

    @staticmethod
    def _append_unique(items: List[Dict[str, Any]], item: Dict[str, Any]) -> None:
        """Append an item unless the same gene and database are already present."""
        if not any(existing.get("gene") == item.get("gene") and
                   existing.get("database") == item.get("database") for existing in items):
            items.append(item)

    def check_abricate_installed(self) -> bool:
        """Check that ABRicate is installed and meets the version requirement."""
        try:
            result = subprocess.run(["abricate", "--version"], capture_output=True, text=True, check=True)
            version_line = result.stdout.strip()
            self.metadata["abricate_version"] = version_line
            self.logger.info("ABRicate version: %s", version_line)
            version_match = re.search(r"(\d+\.\d+\.\d+)", version_line)
            if version_match:
                version = tuple(int(part) for part in version_match.group(1).split("."))
                if version >= (1, 2, 0):
                    self.logger.info("ABRicate version meets requirement (>=1.2.0)")
                    return True
                self.logger.error("ABRicate version too old: %s. Required >=1.2.0", version_match.group(1))
                return False
            self.logger.info("ABRicate installed; version check skipped")
            return True
        except (subprocess.CalledProcessError, FileNotFoundError):
            self.logger.error("ABRicate not found. Install with: conda install -c bioconda abricate")
            return False

    def setup_abricate_databases(self) -> None:
        """Check available ABRicate databases and set up missing ones."""
        self.logger.info("Setting up ABRicate databases...")
        available_dbs = []
        missing_dbs = []
        try:
            check_result = subprocess.run(["abricate", "--list"], capture_output=True, text=True, check=True)
            for db in self.required_databases:
                if db in check_result.stdout:
                    self.logger.info("Database available: %s", db)
                    available_dbs.append(db)
                else:
                    self.logger.warning("Database not available: %s", db)
                    missing_dbs.append(db)
            for db in missing_dbs:
                self.logger.info("Attempting to setup database: %s", db)
                try:
                    subprocess.run(["abricate", "--setupdb", "--db", db],
                                   capture_output=True, text=True, check=True)
                    self.logger.info("Database setup completed: %s", db)
                    available_dbs.append(db)
                except subprocess.CalledProcessError as e:
                    self.logger.error("Failed to setup database %s: %s", db, e.stderr)
            self.required_databases = available_dbs
            self.logger.info("Using databases: %s", ", ".join(self.required_databases))
        except subprocess.CalledProcessError as e:
            self.logger.error("Error checking ABRicate databases: %s", e.stderr)
        except Exception as e:
            self.logger.error("Unexpected error setting up databases: %s", e)

    def run_abricate_single_db(self, genome_file: str, database: str, temp_dir: str) -> Dict[str, Any]:
        """Run ABRicate on one genome with one database."""
        genome_name = self._genome_name(genome_file)
        raw_file = os.path.join(temp_dir, f"abricate_{database}.txt")
        tmp_input = None
        try:
            analysis_input = genome_file
            if genome_file.endswith(".gz"):
                tmp_input = self._decompress_gzip(genome_file)
                analysis_input = tmp_input
            cmd = [
                "abricate", analysis_input,
                "--db", database,
                "--minid", str(self.minid),
                "--mincov", str(self.mincov),
            ]
            self.logger.info("Running ABRicate: %s --db %s (minid=%s, mincov=%s)",
                             genome_name, database, self.minid, self.mincov)
            with open(raw_file, "w") as outfile:
                subprocess.run(cmd, stdout=outfile, stderr=subprocess.PIPE, text=True, check=True)
            hits = self._parse_abricate_output(raw_file)
            for hit in hits:
                if not hit.get("database"):
                    hit["database"] = database
                if tmp_input:
                    hit["file"] = genome_file
            with open(raw_file, "r") as f:
                raw_content = f.read()
            if tmp_input:
                raw_content = raw_content.replace(tmp_input, genome_file)
                raw_content = raw_content.replace(os.path.basename(tmp_input), genome_file)
            return {
                "database": database,
                "genome": genome_name,
                "hits": hits,
                "hit_count": len(hits),
                "raw_content": raw_content,
                "status": "success",
            }
        except subprocess.CalledProcessError as e:
            self.logger.error("ABRicate failed for %s on %s: %s", database, genome_name, e.stderr)
            return {
                "database": database,
                "genome": genome_name,
                "hits": [],
                "hit_count": 0,
                "raw_content": "",
                "status": "failed",
                "error": e.stderr,
            }
        finally:
            if tmp_input:
                self._release_temp_file(tmp_input)

    def _parse_abricate_output(self, abricate_file: str) -> List[Dict[str, Any]]:
        """Parse ABRicate output while preserving fields containing tabs."""
        hits = []
        try:
            with open(abricate_file, "r") as f:
                lines = f.readlines()
            if not lines:
                return hits
            headers = []
            data_lines = []
            for line in lines:
                if line.startswith("#FILE") and not headers:
                    headers = line.strip().replace("#", "").split("\t")
                elif line.strip() and not line.startswith("#"):
                    data_lines.append(line.strip())
            if not headers:
                self.logger.warning("No headers found in %s", abricate_file)
                return hits
            expected_columns = len(headers)
            for line_num, line in enumerate(data_lines, 1):
                parts = line.split("\t")
                if len(parts) > expected_columns:
                    parts = parts[:expected_columns - 1] + ["\t".join(parts[expected_columns - 1:])]
                elif len(parts) < expected_columns:
                    parts.extend([""] * (expected_columns - len(parts)))
                if len(parts) == expected_columns:
                    hit = {header: parts[i] if i < len(parts) else "" for i, header in enumerate(headers)}
                    hits.append({
                        "file": hit.get("FILE", ""),
                        "sequence": hit.get("SEQUENCE", ""),
                        "start": hit.get("START", ""),
                        "end": hit.get("END", ""),
                        "strand": hit.get("STRAND", ""),
                        "gene": hit.get("GENE", ""),
                        "coverage": hit.get("COVERAGE", ""),
                        "coverage_map": hit.get("COVERAGE_MAP", ""),
                        "gaps": hit.get("GAPS", ""),
                        "coverage_percent": hit.get("%COVERAGE", ""),
                        "identity_percent": hit.get("%IDENTITY", ""),
                        "database": hit.get("DATABASE", ""),
                        "accession": hit.get("ACCESSION", ""),
                        "product": hit.get("PRODUCT", ""),
                        "resistance": hit.get("RESISTANCE", ""),
                    })
                else:
                    self.logger.warning("Line %d has %d parts, expected %d", line_num, len(parts), expected_columns)
        except Exception as e:
            self.logger.error("Error parsing %s: %s", abricate_file, e)
        self.logger.info("Parsed %d hits from %s", len(hits), abricate_file)
        return hits

    def _write_merged_raw_tsv(self, results: Dict[str, Dict], output_dir: str) -> None:
        """Merge per-database ABRicate outputs into one raw TSV file."""
        output_file = os.path.join(output_dir, "abricate_raw.tsv")
        header_written = False
        data_lines = 0
        with open(output_file, "w") as f:
            for result in results.values():
                raw = result.get("raw_content", "") or ""
                for line in raw.splitlines():
                    if not line.strip():
                        continue
                    if line.startswith("#"):
                        if not header_written:
                            f.write(line + "\n")
                            header_written = True
                    else:
                        f.write(line + "\n")
                        data_lines += 1
        self.logger.info("Merged raw TSV: %s (%d hits across %d databases)",
                         output_file, data_lines, len(results))

    def analyze_ecc_results(self, all_hits: List[Dict[str, Any]]) -> Dict[str, Any]:
        """Summarize ECC-relevant resistance and virulence findings."""
        analysis = {
            "total_hits": len(all_hits),
            "carbapenemase_status": "negative",
            "esbl_status": "negative",
            "ampc_status": "negative",
            "qnr_status": "negative",
            "critical_resistance_genes": [],
            "high_risk_resistance_genes": [],
            "virulence_genes": [],
            "other_genes": [],
            "resistance_classes": {},
            "total_critical_resistance": 0,
            "total_high_risk_resistance": 0,
            "total_virulence": 0,
        }
        for hit in all_hits:
            gene = hit.get("gene", "")
            database = hit.get("database", "")
            product = hit.get("product", "")
            info = {
                "gene": gene,
                "product": product,
                "database": database,
                "coverage": hit.get("coverage_percent", ""),
                "identity": hit.get("identity_percent", ""),
            }
            tier = self._risk_tier(gene)
            if tier == "critical":
                info["risk_level"] = self._resistance_family(gene)
                self._append_unique(analysis["critical_resistance_genes"], info)
                analysis["carbapenemase_status"] = "positive"
            elif tier == "high":
                info["risk_level"] = self._resistance_family(gene)
                self._append_unique(analysis["high_risk_resistance_genes"], info)
                family = info["risk_level"]
                if family == "ESBL":
                    analysis["esbl_status"] = "positive"
                elif family == "AmpC":
                    analysis["ampc_status"] = "positive"
                elif family == "QNR":
                    analysis["qnr_status"] = "positive"
            elif self._is_virulence_hit(hit):
                info["risk_level"] = "VIRULENCE"
                self._append_unique(analysis["virulence_genes"], info)
            else:
                info["risk_level"] = "DETECTED"
                self._append_unique(analysis["other_genes"], info)
            resistance_class = self._classify_resistance(product, gene, database)
            if resistance_class:
                class_items = analysis["resistance_classes"].setdefault(resistance_class, [])
                if not any(item["gene"] == gene for item in class_items):
                    class_items.append({"gene": gene, "product": product})
        analysis["total_critical_resistance"] = len(analysis["critical_resistance_genes"])
        analysis["total_high_risk_resistance"] = len(analysis["high_risk_resistance_genes"])
        analysis["total_virulence"] = len(analysis["virulence_genes"])
        return analysis

    def _footer(self) -> str:
        """Return the common report footer."""
        return f"""
        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - ABRicate Analysis Module</p>
            <p>Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
"""

    def _quote_header(self, subtitle: str) -> str:
        """Return the common report header."""
        return f"""
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>{self._e(subtitle)}</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>
"""

    def _gene_table(self, items: List[Dict[str, Any]], row_class: str = "",
                    include_risk: bool = False) -> str:
        """Build an HTML table body for analyzed gene hits."""
        rows = ""
        for item in items:
            risk_cell = ""
            if include_risk:
                badge_class = "risk-badge" if row_class == "critical" else "warning-badge"
                risk_cell = f'<td><span class="{badge_class}">{self._e(item.get("risk_level", ""))}</span></td>'
            rows += f"""
                    <tr class="{row_class}">
                        <td><strong>{self._e(item.get('gene', ''))}</strong></td>
                        <td class="product-cell">{self._e(item.get('product', ''))}</td>
                        <td>{self._e(item.get('database', ''))}</td>
                        <td>{self._e(item.get('coverage', ''))}%</td>
                        <td>{self._e(item.get('identity', ''))}%</td>
                        {risk_cell}
                    </tr>
"""
        return rows

    def create_comprehensive_html_report(self, genome_name: str, results: Dict, output_dir: str) -> None:
        """Create the per-genome ABRicate HTML report."""
        all_hits = []
        for db_result in results.values():
            all_hits.extend(db_result["hits"])
        analysis = self.analyze_ecc_results(all_hits)
        critical_items = analysis["critical_resistance_genes"]
        high_items = analysis["high_risk_resistance_genes"]
        virulence_items = analysis["virulence_genes"]
        other_items = analysis["other_genes"]

        critical_banner = ""
        if critical_items:
            badges = "".join(f'<span class="risk-badge">{self._e(item["gene"])}</span>' for item in critical_items)
            critical_banner = f"""
        <div class="report-section" style="border-left: 4px solid #b91c1c; background: #fef2f2;">
            <h2 style="color: #b91c1c; border-bottom: 2px solid #b91c1c;">Critical Resistance Alert: Carbapenemase Genes Detected</h2>
            <p><strong>{len(critical_items)} carbapenemase family gene(s) found:</strong></p>
            <div style="margin: 10px 0;">{badges}</div>
            <p class="note">Carbapenemase genes can confer resistance to last-resort beta-lactam antibiotics. Correlate with phenotypic susceptibility and infection control measures.</p>
        </div>
"""

        high_banner = ""
        if high_items and not critical_items:
            badges = "".join(f'<span class="warning-badge">{self._e(item["gene"])}</span>' for item in high_items)
            high_banner = f"""
        <div class="report-section" style="border-left: 4px solid #b45309; background: #fffbeb;">
            <h2 style="color: #b45309; border-bottom: 2px solid #b45309;">High-Risk Resistance Genes Detected</h2>
            <p><strong>{len(high_items)} ESBL/AmpC/qnr family gene(s) found:</strong></p>
            <div style="margin: 10px 0;">{badges}</div>
        </div>
"""

        class_blocks = ""
        for class_name, genes in analysis["resistance_classes"].items():
            gene_list = ", ".join(item["gene"] for item in genes)
            class_blocks += f"""
                <div style="margin: 10px 0; padding: 10px; background: #f8fafc; border-radius: 6px; border-left: 3px solid #0f766e;">
                    <strong>{self._e(class_name)}</strong> ({len(genes)} gene(s))
                    <br><span style="color: #52525b;">{self._e(gene_list)}</span>
                </div>
"""
        resistance_section = ""
        if class_blocks:
            resistance_section = f"""
        <div class="report-section">
            <h2>Resistance Classes Detected</h2>
            {class_blocks}
        </div>
"""

        critical_section = ""
        if critical_items:
            critical_section = f"""
        <div class="report-section">
            <h2>Critical Resistance Genes</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Gene</th><th>Product</th><th>Database</th><th>Coverage</th><th>Identity</th><th>Risk Level</th></tr></thead>
                    <tbody>{self._gene_table(critical_items, 'critical', True)}
                    </tbody>
                </table>
            </div>
        </div>
"""
        high_section = ""
        if high_items:
            high_section = f"""
        <div class="report-section">
            <h2>High-Risk Resistance Genes</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Gene</th><th>Product</th><th>Database</th><th>Coverage</th><th>Identity</th><th>Risk Level</th></tr></thead>
                    <tbody>{self._gene_table(high_items, 'high-risk', True)}
                    </tbody>
                </table>
            </div>
        </div>
"""
        virulence_section = ""
        if virulence_items:
            virulence_section = f"""
        <div class="report-section">
            <h2>Virulence-Associated Genes</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Gene</th><th>Product</th><th>Database</th><th>Coverage</th><th>Identity</th></tr></thead>
                    <tbody>{self._gene_table(virulence_items, 'present')}
                    </tbody>
                </table>
            </div>
        </div>
"""
        other_section = ""
        if other_items:
            other_section = f"""
        <div class="report-section">
            <h2>Other Detected Genes</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Gene</th><th>Product</th><th>Database</th><th>Coverage</th><th>Identity</th></tr></thead>
                    <tbody>{self._gene_table(other_items)}
                    </tbody>
                </table>
            </div>
        </div>
"""

        database_rows = ""
        for db, result in results.items():
            status_class = "success" if result["status"] == "success" else "failed"
            database_rows += f"""
                    <tr>
                        <td>{self._e(db)}</td>
                        <td>{result['hit_count']}</td>
                        <td class="{status_class}">{self._e(result['status'])}</td>
                    </tr>
"""
        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - ABRicate Report - {self._e(genome_name)}</title>
    <style>{REPORT_CSS}</style>
</head>
<body>
    <div class="container">
        {self._quote_header(f'ABRicate Analysis - {genome_name}')}
        {critical_banner}
        {high_banner}
        <div class="report-section">
            <h2>Sample Information</h2>
            <p><strong>Genome:</strong> {self._e(genome_name)}</p>
            <p><strong>Tool Version:</strong> {self._e(self.metadata['version'])}</p>
            <p><strong>ABRicate:</strong> {self._e(self.metadata['abricate_version'])}</p>
            <p><strong>Analysis Date:</strong> {self._e(self.metadata['analysis_date'])}</p>
        </div>
        <div class="report-section">
            <h2>ABRicate Summary</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Total Hits</div><div class="metric-value">{analysis['total_hits']}</div></div>
                <div class="metric-card"><div class="metric-label">Critical Resistance</div><div class="metric-value" style="color: #b91c1c;">{analysis['total_critical_resistance']}</div></div>
                <div class="metric-card"><div class="metric-label">High-Risk Resistance</div><div class="metric-value">{analysis['total_high_risk_resistance']}</div></div>
                <div class="metric-card"><div class="metric-label">Virulence-Associated</div><div class="metric-value">{analysis['total_virulence']}</div></div>
            </div>
            <p style="margin-top: 15px;"><strong>Carbapenemase:</strong> {analysis['carbapenemase_status']} | <strong>ESBL:</strong> {analysis['esbl_status']} | <strong>AmpC:</strong> {analysis['ampc_status']} | <strong>QNR:</strong> {analysis['qnr_status']}</p>
        </div>
        {resistance_section}
        {critical_section}
        {high_section}
        {virulence_section}
        {other_section}
        <div class="report-section">
            <h2>Database Results Summary</h2>
            <div class="table-responsive">
                <table class="summary-table">
                    <thead><tr><th>Database</th><th>Hits</th><th>Status</th></tr></thead>
                    <tbody>{database_rows}
                    </tbody>
                </table>
            </div>
        </div>
        {self._footer()}
    </div>
    {QUOTE_SCRIPT}
</body>
</html>"""
        html_file = os.path.join(output_dir, f"{genome_name}_comprehensive_abricate_report.html")
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        self.logger.info("Comprehensive ABRicate HTML report generated: %s", html_file)

    def create_database_summaries(self, all_results: Dict[str, Any], output_base: str) -> None:
        """Create per-database TSV summaries and HTML reports."""
        self.logger.info("Creating database summary files and HTML reports...")
        db_results: Dict[str, List[Dict[str, Any]]] = {}
        for genome_name, genome_result in all_results.items():
            for db, db_result in genome_result["results"].items():
                db_results.setdefault(db, [])
                for hit in db_result["hits"]:
                    hit_with_genome = hit.copy()
                    hit_with_genome["genome"] = genome_name
                    db_results[db].append(hit_with_genome)
        for db, hits in db_results.items():
            if not hits:
                self.logger.info("No hits for database %s, skipping summary", db)
                continue
            summary_file = os.path.join(output_base, f"{db}_abricate_summary.tsv")
            headers = list(hits[0].keys())
            with open(summary_file, "w", encoding="utf-8") as f:
                f.write("\t".join(headers) + "\n")
                for hit in hits:
                    f.write("\t".join(str(hit.get(header, "")) for header in headers) + "\n")
            self.logger.info("Created %s summary: %s (%d hits)", db, summary_file, len(hits))
            self._create_database_summary_html(db, hits, output_base)

    def create_master_json_summary(self, all_results: Dict[str, Any], output_base: str) -> Dict[str, Any]:
        """Create the master JSON summary across genomes and databases."""
        self.logger.info("Creating master JSON summary...")
        master_summary = {
            "metadata": {
                "tool": "Enteroscope ABRicate Module",
                "version": self.metadata["version"],
                "analysis_date": self.metadata["analysis_date"],
                "total_genomes": len(all_results),
                "databases_used": self.required_databases,
            },
            "genome_summaries": {},
            "critical_findings": {},
            "cross_database_patterns": {},
        }
        for genome_name, genome_result in all_results.items():
            all_genome_hits = []
            for db_result in genome_result["results"].values():
                all_genome_hits.extend(db_result["hits"])
            analysis = self.analyze_ecc_results(all_genome_hits)
            master_summary["genome_summaries"][genome_name] = {
                "total_hits": genome_result["total_hits"],
                "carbapenemase_status": analysis["carbapenemase_status"],
                "esbl_status": analysis["esbl_status"],
                "ampc_status": analysis["ampc_status"],
                "qnr_status": analysis["qnr_status"],
                "critical_resistance_genes": analysis["total_critical_resistance"],
                "high_risk_resistance_genes": analysis["total_high_risk_resistance"],
                "virulence_genes": analysis["total_virulence"],
                "databases_with_hits": [db for db, res in genome_result["results"].items() if res["hit_count"] > 0],
            }
            if analysis["carbapenemase_status"] == "positive":
                master_summary["critical_findings"].setdefault("carbapenemase_genomes", []).append(genome_name)
            if analysis["esbl_status"] == "positive":
                master_summary["critical_findings"].setdefault("esbl_genomes", []).append(genome_name)

        all_hits_by_gene: Dict[str, Dict[str, Any]] = {}
        for genome_name, genome_result in all_results.items():
            for db_result in genome_result["results"].values():
                for hit in db_result["hits"]:
                    gene = hit.get("gene", "")
                    entry = all_hits_by_gene.setdefault(gene, {
                        "count": 0, "genomes": [], "products": set(), "databases": set(),
                    })
                    entry["count"] += 1
                    if genome_name not in entry["genomes"]:
                        entry["genomes"].append(genome_name)
                    entry["products"].add(hit.get("product", ""))
                    entry["databases"].add(hit.get("database", ""))
        for entry in all_hits_by_gene.values():
            entry["products"] = sorted(entry["products"])
            entry["databases"] = sorted(entry["databases"])
        common_genes = {gene: data for gene, data in all_hits_by_gene.items() if data["count"] > 1}
        master_summary["cross_database_patterns"] = {
            "total_genes_found": len(all_hits_by_gene),
            "common_genes": common_genes,
            "top_genes": sorted(all_hits_by_gene.items(), key=lambda x: x[1]["count"], reverse=True)[:20],
        }
        json_file = os.path.join(output_base, "abricate_master_summary.json")
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(master_summary, f, indent=2, default=str)
        self.logger.info("Created master JSON summary: %s", json_file)
        return master_summary

    def _create_database_summary_html(self, database: str, hits: List[Dict[str, Any]], output_base: str) -> None:
        """Create an HTML summary for one database across all genomes."""
        unique_genomes = sorted({hit["genome"] for hit in hits})
        genes_per_genome: Dict[str, set] = {genome: set() for genome in unique_genomes}
        gene_frequency: Dict[str, set] = {}
        for hit in hits:
            genes_per_genome.setdefault(hit["genome"], set()).add(hit.get("gene", ""))
            gene_frequency.setdefault(hit.get("gene", ""), set()).add(hit["genome"])
        genome_rows = ""
        for genome in unique_genomes:
            genes = genes_per_genome.get(genome, set())
            genome_rows += f"""
                    <tr>
                        <td><strong>{self._e(genome)}</strong></td>
                        <td>{len(genes)}</td>
                        <td class="product-cell">{self._e(', '.join(sorted(genes)))}</td>
                    </tr>
"""
        frequency_rows = ""
        for gene, genomes in sorted(gene_frequency.items(), key=lambda x: len(x[1]), reverse=True):
            frequency_rows += f"""
                    <tr>
                        <td><strong>{self._e(gene)}</strong></td>
                        <td>{len(genomes)}</td>
                        <td class="product-cell">{self._e(', '.join(sorted(genomes)))}</td>
                    </tr>
"""
        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - Batch ABRicate Summary - {self._e(database.upper())}</title>
    <style>{REPORT_CSS}</style>
</head>
<body>
    <div class="container" style="max-width: 1800px;">
        {self._quote_header(f'Batch ABRicate Summary - {database.upper()} Database')}
        <div class="report-section">
            <h2>Batch ABRicate Summary - {self._e(database.upper())} Database</h2>
            <div class="stats-grid">
                <div class="stat-card"><div class="stat-value">{len(hits)}</div><div class="stat-label">TOTAL HITS</div></div>
                <div class="stat-card"><div class="stat-value">{len(unique_genomes)}</div><div class="stat-label">GENOMES ANALYZED</div></div>
                <div class="stat-card"><div class="stat-value">{len(gene_frequency)}</div><div class="stat-label">UNIQUE GENES</div></div>
                <div class="stat-card"><div class="stat-value">{datetime.now().strftime('%Y-%m-%d')}</div><div class="stat-label">ANALYSIS DATE</div></div>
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
        {self._footer()}
    </div>
    {QUOTE_SCRIPT}
</body>
</html>"""
        html_file = os.path.join(output_base, f"{database}_summary_report.html")
        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        self.logger.info("Database summary HTML report: %s", html_file)

    def process_single_genome(self, genome_file: str, output_base: str = "abricate_results") -> Dict[str, Any]:
        """Process one genome and emit its HTML report and merged raw TSV."""
        genome_name = self._genome_name(genome_file)
        results_dir = os.path.join(output_base, genome_name)
        self.logger.info("=== PROCESSING GENOME: %s ===", genome_name)
        os.makedirs(results_dir, exist_ok=True)
        results: Dict[str, Any] = {}
        with tempfile.TemporaryDirectory() as temp_dir:
            for db in self.required_databases:
                result = self.run_abricate_single_db(genome_file, db, temp_dir)
                results[db] = result
                self.logger.info("%s: %d hits (%s)", db, result["hit_count"], result["status"])
            self._write_merged_raw_tsv(results, results_dir)
        for db_result in results.values():
            db_result.pop("raw_content", None)
        self.create_comprehensive_html_report(genome_name, results, results_dir)
        return {
            "genome": genome_name,
            "results": results,
            "total_hits": sum(result["hit_count"] for result in results.values()),
        }

    def process_multiple_genomes(self, genome_pattern: str, output_base: str = "abricate_results") -> Dict[str, Any]:
        """Process all genomes matching a pattern, optionally in parallel."""
        if not self.check_abricate_installed():
            raise RuntimeError("ABRicate not properly installed")
        self.setup_abricate_databases()
        if not self.required_databases:
            raise RuntimeError("No ABRicate databases are available")
        fasta_patterns = [
            genome_pattern,
            f"{genome_pattern}.fasta", f"{genome_pattern}.fa", f"{genome_pattern}.fna", f"{genome_pattern}.faa",
            f"{genome_pattern}.gz",
            f"{genome_pattern}.fasta.gz", f"{genome_pattern}.fa.gz", f"{genome_pattern}.fna.gz", f"{genome_pattern}.faa.gz",
        ]
        genome_files = []
        for pattern in fasta_patterns:
            genome_files.extend(glob.glob(pattern))
        genome_files = sorted(set(genome_files))
        if not genome_files:
            raise FileNotFoundError(f"No FASTA files found matching pattern: {genome_pattern}")
        self.logger.info("Found %d genomes: %s", len(genome_files), [Path(f).name for f in genome_files])
        os.makedirs(output_base, exist_ok=True)
        all_results: Dict[str, Any] = {}
        max_concurrent = max(1, min(len(genome_files), self.cpus, max(1, int(self.available_ram / 2))))
        self.logger.info("Using up to %d concurrent ABRicate job(s)", max_concurrent)
        if len(genome_files) > 1 and max_concurrent > 1:
            with ThreadPoolExecutor(max_workers=max_concurrent) as executor:
                future_to_genome = {
                    executor.submit(self.process_single_genome, genome, output_base): genome
                    for genome in genome_files
                }
                for future in as_completed(future_to_genome):
                    genome = future_to_genome[future]
                    try:
                        result = future.result()
                        all_results[result["genome"]] = result
                        self.logger.info("Completed: %s (%d total hits)", result["genome"], result["total_hits"])
                    except Exception as e:
                        self.logger.error("Failed: %s - %s", genome, e)
        else:
            for genome in genome_files:
                try:
                    result = self.process_single_genome(genome, output_base)
                    all_results[result["genome"]] = result
                    self.logger.info("Completed: %s (%d total hits)", result["genome"], result["total_hits"])
                except Exception as e:
                    self.logger.error("Failed: %s - %s", genome, e)
        self.create_database_summaries(all_results, output_base)
        self.create_master_json_summary(all_results, output_base)
        self.logger.info("=== ANALYSIS COMPLETE ===")
        self.logger.info("Processed %d genomes", len(all_results))
        self.logger.info("Results saved to: %s", output_base)
        return all_results


def main() -> None:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Enteroscope ABRicate Analysis - Enterobacter cloacae complex genomes",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python abricate_module.py "*.fna"
  python abricate_module.py "*.fna" --minid 85 --mincov 90
  python abricate_module.py "*.fa" --output my_results --cpus 4
  python abricate_module.py "*.fna" --databases ncbi,card,resfinder,vfdb

Thresholds:
  --minid and --mincov control ABRicate hit stringency. Higher values produce
  fewer but more confident hits. Default: 80/80.

Supported FASTA extensions: .fasta, .fa, .fna, .faa and their .gz variants.

Outputs:
  Per genome:
    {genome}_comprehensive_abricate_report.html
    abricate_raw.tsv
  Batch-level:
    {db}_abricate_summary.tsv
    {db}_summary_report.html
    abricate_master_summary.json
        """,
    )
    parser.add_argument("pattern", help="File pattern for genomes (e.g., '*.fasta', 'genomes/*.fna')")
    parser.add_argument("--cpus", "-c", type=int, default=None, help="Number of CPU cores to use")
    parser.add_argument("--output", "-o", default="abricate_results", help="Output directory")
    parser.add_argument("--minid", type=int, default=80, help="Minimum percent identity (default: 80)")
    parser.add_argument("--mincov", type=int, default=80, help="Minimum percent coverage (default: 80)")
    parser.add_argument("--databases", default=None, help="Comma-separated ABRicate databases to use")
    args = parser.parse_args()
    databases = [item.strip() for item in args.databases.split(",") if item.strip()] if args.databases else None
    executor = EnteroscopeAbricateAnalyzer(cpus=args.cpus, minid=args.minid, mincov=args.mincov, databases=databases)
    try:
        results = executor.process_multiple_genomes(args.pattern, args.output)
        total_critical = 0
        carbapenemase_positive = 0
        esbl_positive = 0
        for genome_name, result in results.items():
            all_genome_hits = []
            for db_result in result["results"].values():
                all_genome_hits.extend(db_result["hits"])
            analysis = executor.analyze_ecc_results(all_genome_hits)
            executor.logger.info("%s: %d total hits, %d critical resistance, carbapenemase=%s, ESBL=%s",
                                 genome_name, result["total_hits"], analysis["total_critical_resistance"],
                                 analysis["carbapenemase_status"], analysis["esbl_status"])
            total_critical += analysis["total_critical_resistance"]
            carbapenemase_positive += analysis["carbapenemase_status"] == "positive"
            esbl_positive += analysis["esbl_status"] == "positive"
        executor.logger.info("=" * 60)
        executor.logger.info("Enteroscope ABRicate - FINAL SUMMARY")
        executor.logger.info("Genomes processed: %d", len(results))
        executor.logger.info("Total critical resistance genes: %d", total_critical)
        executor.logger.info("Carbapenemase-positive genomes: %d", carbapenemase_positive)
        executor.logger.info("ESBL-positive genomes: %d", esbl_positive)
        executor.logger.info("Databases used: %s", ", ".join(executor.required_databases))
        executor.logger.info("Results directory: %s", args.output)
        if carbapenemase_positive:
            executor.logger.warning("Carbapenemase genes detected. Correlate with phenotypic susceptibility and infection control measures.")
    except Exception as e:
        executor.logger.error("Analysis failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
