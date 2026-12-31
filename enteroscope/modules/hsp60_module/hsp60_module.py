#!/usr/bin/env python3
"""
Enteroscope hsp60 Module - sample-level hsp60 cluster assignment with HTML reports.

Drives BLAST+ directly from Python: one makeblastdb build per run and one
blastn search per input file, with single-pass parsing and best-hit selection.

Each input file is treated as one sample. All sequences (contigs) in the file
are tested, and the sample receives one overall assignment based on its best
hit. One HTML report is written per sample, named <sample>_hsp60_report.html,
including a per-contig breakdown so every result is traceable.
Logic adpated from https://github.com/karubiotools/hsp60ECCtool
Credits to karubiotools

Assignment tiers:
    Pass   - best hit identity >= pass identity threshold (default 95%)
    Review - best hit identity between blast and pass thresholds (default 90-95%);
             possible non-ECC organism or divergent ECC strain, confirm with fastANI
    Failed - no significant hit

Batch-level outputs:
    hsp60_summary.tsv       (sample-level)
    hsp60_contigs.tsv       (contig-level detail)
    hsp60_summary.html
    hsp60_summary.json

Plain and gzip-compressed (.gz) input files are supported.

Requires BLAST+ (blastn and makeblastdb) on the PATH.
"""

import argparse
import atexit
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional

DEFAULT_DATABASE = Path(__file__).resolve().parent / "data" / "database.fasta"
DEFAULT_BLAST_IDENTITY = 90.0
DEFAULT_PASS_IDENTITY = 95.0
BLAST_OUTFMT = "6 qseqid sseqid pident length evalue bitscore"

STATUS_COLORS = {"Pass": "#15803d", "Review": "#b45309", "Failed": "#b91c1c"}

SAMPLE_TSV_COLUMNS = [
    "Sample", "Source File", "Status", "Hsp60 Cluster",
    "Sutton GG et al. associated species and clade",
    "Wu W et al. associated species or taxon",
    "% identity", "Reference assembly", "Assigned Contig", "Contigs Tested",
]

CONTIG_TSV_COLUMNS = [
    "Sample", "Contig", "Status", "Hsp60 Cluster", "% identity",
    "Reference assembly", "E-value", "Bitscore",
]


class EnteroscopeHSP60Analyzer:
    """Assign hsp60 clusters to samples using BLAST+ against a reference database."""

    def __init__(self, database: Path, blast_identity: float = DEFAULT_BLAST_IDENTITY,
                 pass_identity: float = DEFAULT_PASS_IDENTITY, threads: int = 4):
        """Initialize the analyzer.

        Args:
            database: Reference FASTA with headers encoded as
                Cluster__Sutton_taxon__Wu_taxon__Assembly.
            blast_identity: Minimum BLAST percent identity to report a hit.
            pass_identity: Identity at or above which a sample is marked Pass.
            threads: Number of BLAST threads.
        """
        self.database = Path(database)
        if not self.database.exists():
            raise FileNotFoundError(f"Reference database not found: {self.database}")
        for tool in ("makeblastdb", "blastn"):
            if not shutil.which(tool):
                raise RuntimeError(
                    f"BLAST+ tool '{tool}' not found on PATH. Install BLAST+ and retry."
                )
        if pass_identity < blast_identity:
            raise ValueError("pass identity threshold cannot be below the BLAST identity threshold.")
        self.blast_identity = blast_identity
        self.pass_identity = pass_identity
        self.threads = threads
        self._temp_files: List[str] = []
        self._temp_dirs: List[str] = []
        self._blast_db: Optional[str] = None
        atexit.register(self._cleanup)

    def _cleanup(self) -> None:
        """Remove all temporary files and directories at process exit."""
        for tmp_path in list(self._temp_files):
            self._release_temp_file(tmp_path)
        for tmp_dir in list(self._temp_dirs):
            shutil.rmtree(tmp_dir, ignore_errors=True)
            self._temp_dirs.remove(tmp_dir)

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
    def _safe_name(label: str) -> str:
        """Return a filesystem-safe version of a sample label."""
        return re.sub(r"[^A-Za-z0-9_.-]", "_", label)

    @staticmethod
    def sample_stem(filename: str) -> str:
        """Return the sample name derived from the input file name."""
        name = filename[:-3] if filename.endswith(".gz") else filename
        return Path(name).stem

    def find_input_files(self, input_path: str) -> List[Path]:
        """Return a sorted list of sequence files for a file or directory input."""
        if os.path.isfile(input_path):
            return [Path(input_path)]
        extensions = ["*.fna", "*.fasta", "*.fa", "*.fn", "*.fna.gz", "*.fasta.gz", "*.fa.gz"]
        files = []
        for ext in extensions:
            files.extend(glob.glob(os.path.join(input_path, ext)))
        return sorted(set(Path(f) for f in files if os.path.isfile(f)))

    @staticmethod
    def read_query_ids(fasta_path: str) -> List[str]:
        """Return sequence IDs from a FASTA file, preserving input order."""
        ids = []
        with open(fasta_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    parts = line[1:].split()
                    if parts:
                        ids.append(parts[0])
        return ids

    def _ensure_blast_db(self) -> str:
        """Build the BLAST database in a temporary directory and return its path."""
        if self._blast_db:
            return self._blast_db
        tmp_dir = tempfile.mkdtemp(prefix="enteroscope_hsp60_blast_")
        self._temp_dirs.append(tmp_dir)
        db_path = os.path.join(tmp_dir, "hsp60_db")
        subprocess.run(
            ["makeblastdb", "-in", str(self.database), "-dbtype", "nucl", "-out", db_path],
            check=True, capture_output=True, text=True,
        )
        self._blast_db = db_path
        return db_path

    def _run_blast(self, query_fasta: str) -> Dict[str, Dict]:
        """Run blastn and return the best hit per query sequence."""
        fd, out_path = tempfile.mkstemp(suffix=".blast")
        os.close(fd)
        self._temp_files.append(out_path)
        cmd = [
            "blastn", "-query", query_fasta, "-db", self._ensure_blast_db(),
            "-task", "megablast", "-perc_identity", str(self.blast_identity),
            "-evalue", "0.001", "-num_threads", str(self.threads),
            "-outfmt", BLAST_OUTFMT, "-out", out_path,
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)

        best: Dict[str, Dict] = {}
        with open(out_path, "r", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                qseqid, sseqid, pident, length, evalue, bitscore = parts[:6]
                try:
                    hit = {
                        "sseqid": sseqid,
                        "pident": float(pident),
                        "length": int(float(length)),
                        "evalue": float(evalue),
                        "bitscore": float(bitscore),
                    }
                except ValueError:
                    continue
                current = best.get(qseqid)
                if current is None or (hit["evalue"], -hit["bitscore"]) < (
                    current["evalue"], -current["bitscore"]
                ):
                    best[qseqid] = hit
        self._release_temp_file(out_path)
        return best

    @staticmethod
    def parse_reference_header(sseqid: str) -> Dict:
        """Parse a reference header into cluster, taxon, and assembly fields."""
        parts = sseqid.split("__")
        if len(parts) >= 4:
            return {
                "cluster": parts[0],
                "sutton": parts[1].replace("_", " "),
                "wu": parts[2].replace("_", " "),
                "assembly": parts[3].replace("_", "."),
            }
        return {"cluster": parts[0] if parts else "NA", "sutton": "NA", "wu": "NA", "assembly": "NA"}

    def classify(self, identity: Optional[float]) -> str:
        """Return the assignment tier for a numeric identity value."""
        if identity is None:
            return "Failed"
        if identity >= self.pass_identity:
            return "Pass"
        return "Review"

    def analyze_file(self, fasta_file: Path) -> List[Dict]:
        """Assign hsp60 clusters for every sequence (contig) in one input file."""
        tmp_input = None
        try:
            if fasta_file.name.endswith(".gz"):
                tmp_input = self._decompress_gzip(str(fasta_file))
                input_path = tmp_input
            else:
                input_path = str(fasta_file)

            query_ids = self.read_query_ids(input_path)
            hits = self._run_blast(input_path)

            results = []
            for qid in query_ids:
                hit = hits.get(qid)
                result = {
                    "sequence": qid,
                    "status": "Failed",
                    "cluster": "NA",
                    "sutton": "NA",
                    "wu": "NA",
                    "identity": "NA",
                    "identity_value": None,
                    "assembly": "NA",
                    "evalue": "NA",
                    "bitscore": "NA",
                    "reference_header": "",
                }
                if hit:
                    reference = self.parse_reference_header(hit["sseqid"])
                    result.update({
                        "status": self.classify(hit["pident"]),
                        "cluster": reference["cluster"],
                        "sutton": reference["sutton"],
                        "wu": reference["wu"],
                        "identity": f"{hit['pident']:.2f}",
                        "identity_value": hit["pident"],
                        "assembly": reference["assembly"],
                        "evalue": f"{hit['evalue']:.2e}",
                        "bitscore": f"{hit['bitscore']:.1f}",
                        "reference_header": hit["sseqid"],
                    })
                results.append(result)
            return results
        finally:
            if tmp_input:
                self._release_temp_file(tmp_input)

    @staticmethod
    def build_sample(fasta_file: Path, contigs: List[Dict], error: str = "") -> Dict:
        """Aggregate contig-level results into one sample-level assignment."""
        hits = [c for c in contigs if c["identity_value"] is not None]
        best = max(hits, key=lambda c: c["identity_value"]) if hits else None
        sample = {
            "sample": EnteroscopeHSP60Analyzer.sample_stem(fasta_file.name),
            "source": fasta_file.name,
            "status": best["status"] if best else "Failed",
            "best": best,
            "contigs": contigs,
            "error": error,
        }
        return sample

    def run(self, input_path: str, output_dir: Path) -> List[Dict]:
        """Analyze all input files, write per-sample reports and batch summaries."""
        output_dir.mkdir(parents=True, exist_ok=True)
        files = self.find_input_files(input_path)
        if not files:
            print(f"No sequence files found for input: {input_path}")
            return []

        samples: List[Dict] = []
        for fasta_file in files:
            print(f"Processing: {fasta_file.name}")
            try:
                contigs = self.analyze_file(fasta_file)
                sample = self.build_sample(fasta_file, contigs)
            except subprocess.CalledProcessError as e:
                print(f"  BLAST failed for {fasta_file.name}: {e}")
                sample = self.build_sample(fasta_file, [], error=str(e))
            samples.append(sample)
            self.generate_html_report(sample, output_dir)

            best = sample["best"]
            if best:
                print(f"  {sample['sample']}: {sample['status']} - {best['cluster']} "
                      f"({best['identity']}% on {best['sequence']}); "
                      f"{len(contigs)} contig(s) tested")
            else:
                print(f"  {sample['sample']}: {sample['status']} - no hsp60 assignment; "
                      f"{len(sample['contigs'])} contig(s) tested")

        self.create_summaries(samples, output_dir)
        return samples

    def generate_html_report(self, sample: Dict, output_dir: Path):
        """Write one HTML report per sample, including the per-contig breakdown."""
        report_name = f"{self._safe_name(sample['sample'])}_hsp60_report.html"
        report_path = output_dir / report_name

        status = sample["status"]
        status_color = STATUS_COLORS[status]
        best = sample["best"]

        error_block = ""
        if sample.get("error"):
            error_block = f"""
        <div class="report-section" style="border-left: 4px solid #b91c1c; background: #fef2f2;">
            <h2 style="color: #b91c1c; border-bottom: 2px solid #b91c1c;">Analysis Error</h2>
            <p style="color: #7f1d1d;">{sample['error']}</p>
        </div>
"""

        assignment_cards = ""
        if best:
            assignment_cards = f"""
            <div class="metrics-grid">
                <div class="metric-card">
                    <div class="metric-label">Assignment Status</div>
                    <div class="metric-value" style="color: {status_color};">{status}</div>
                </div>
                <div class="metric-card"><div class="metric-label">Hsp60 Cluster</div><div class="metric-value">{best['cluster']}</div></div>
                <div class="metric-card"><div class="metric-label">% Identity</div><div class="metric-value">{best['identity']}</div></div>
                <div class="metric-card"><div class="metric-label">Reference Assembly</div><div class="metric-value">{best['assembly']}</div></div>
                <div class="metric-card"><div class="metric-label">Assigned Contig</div><div class="metric-value" style="font-size: 18px;">{best['sequence']}</div></div>
            </div>

            <h3>Taxonomic Assignment</h3>
            <div class="metrics-grid">
                <div class="metric-card">
                    <div class="metric-label">Sutton et al. species and clade</div>
                    <div class="metric-value" style="font-size: 18px;">{best['sutton']}</div>
                </div>
                <div class="metric-card">
                    <div class="metric-label">Wu et al. species or taxon</div>
                    <div class="metric-value" style="font-size: 18px;">{best['wu']}</div>
                </div>
            </div>
            <h3>Reference Header</h3>
            <div class="profile-box">
                <code style="font-size: 13px; color: #0f172a;">{best['reference_header']}</code>
            </div>
"""
        else:
            assignment_cards = f"""
            <div class="metrics-grid">
                <div class="metric-card">
                    <div class="metric-label">Assignment Status</div>
                    <div class="metric-value" style="color: {status_color};">{status}</div>
                </div>
            </div>
            <p style="color: #52525b; margin-top: 15px;">No significant hsp60 match was found
            at the selected identity threshold. The sample may derive from a non-ECC organism,
            carry a divergent hsp60, or be of insufficient quality.</p>
"""

        review_note = ""
        if status == "Review":
            review_note = """
            <div class="report-section" style="border-left: 4px solid #b45309; background: #fffbeb;">
                <h2 style="color: #b45309; border-bottom: 2px solid #b45309;">Review Recommended</h2>
                <p style="color: #78350f;">
                    The best hsp60 match is below the Pass identity threshold. This may indicate a
                    non-ECC organism with a conserved hsp60 homolog, or a divergent ECC strain.
                    Confirm species identity with whole-genome fastANI analysis before use.
                </p>
            </div>
"""

        contig_rows = ""
        for contig in sample["contigs"]:
            contig_color = STATUS_COLORS[contig["status"]]
            contig_rows += f"""
                        <tr>
                            <td><strong>{contig['sequence']}</strong></td>
                            <td style="color: {contig_color}; font-weight: bold;">{contig['status']}</td>
                            <td>{contig['cluster']}</td>
                            <td>{contig['identity']}</td>
                            <td>{contig['assembly']}</td>
                        </tr>
"""
        if not contig_rows:
            contig_rows = '<tr><td colspan="5">No contigs available.</td></tr>'

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - hsp60 Report - {sample['sample']}</title>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ background: #f8fafc; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; color: #18181b; padding: 20px; min-height: 100vh; }}
        .container {{ max-width: 1400px; margin: 0 auto; }}
        .header {{ background: #0f172a; color: #ffffff; padding: 25px; border-radius: 8px; border-bottom: 4px solid #0f766e; text-align: center; margin-bottom: 25px; }}
        .header h1 {{ font-size: 28px; letter-spacing: 3px; }}
        .header p {{ color: #d4d4d8; margin-top: 6px; font-size: 14px; }}
        .quote-container {{ background: rgba(255, 255, 255, 0.08); border: 1px solid rgba(255, 255, 255, 0.15); padding: 15px 20px; border-radius: 8px; margin-top: 15px; text-align: center; min-height: 70px; display: flex; flex-direction: column; justify-content: center; transition: opacity 0.5s ease-in-out; }}
        .quote-text {{ font-size: 15px; font-style: italic; color: #ffffff; margin-bottom: 6px; }}
        .quote-author {{ font-size: 12px; color: #5eead4; font-weight: bold; }}
        .report-section {{ background: #ffffff; color: #18181b; padding: 25px; border-radius: 8px; margin-bottom: 20px; border: 1px solid #e4e4e7; }}
        .report-section h2 {{ color: #0f172a; border-bottom: 2px solid #0f766e; padding-bottom: 8px; margin-bottom: 18px; font-size: 20px; }}
        .report-section h3 {{ color: #0f172a; margin: 20px 0 10px 0; font-size: 16px; }}
        .metrics-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 20px; margin-top: 15px; }}
        .metric-card {{ background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 18px; border-radius: 6px; }}
        .metric-label {{ font-size: 13px; color: #52525b; margin-bottom: 5px; }}
        .metric-value {{ font-size: 22px; font-weight: bold; }}
        .profile-box {{ background: #f8fafc; padding: 15px; border-radius: 8px; margin: 15px 0; border-left: 4px solid #0f766e; word-break: break-all; }}
        .stat-table {{ width: 100%; border-collapse: collapse; margin: 20px 0; background: #ffffff; border: 1px solid #e4e4e7; }}
        .stat-table th {{ background: #0f172a; color: #ffffff; padding: 12px; text-align: left; font-weight: bold; }}
        .stat-table td {{ padding: 10px; border-bottom: 1px solid #e4e4e7; }}
        .stat-table tr:nth-child(even) {{ background-color: #fafafa; }}
        .note {{ font-size: 13px; color: #52525b; margin-top: 15px; }}
        .footer {{ text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }}
        .footer strong {{ color: #ffffff; }}
        @media (max-width: 768px) {{ .metrics-grid {{ grid-template-columns: 1fr; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>hsp60 Report - {sample['sample']}</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        {error_block}
        {review_note}

        <div class="report-section">
            <h2>Sample Information</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Sample Name</div><div class="metric-value">{sample['sample']}</div></div>
                <div class="metric-card"><div class="metric-label">Source File</div><div class="metric-value">{sample['source']}</div></div>
                <div class="metric-card"><div class="metric-label">Contigs Tested</div><div class="metric-value">{len(sample['contigs'])}</div></div>
                <div class="metric-card"><div class="metric-label">Analysis Date</div><div class="metric-value">{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</div></div>
            </div>
        </div>

        <div class="report-section">
            <h2>hsp60 Cluster Assignment</h2>
            {assignment_cards}
            <p class="note">Status tiers: Pass = best hit identity &gt;= {self.pass_identity}%;
            Review = between {self.blast_identity}% and {self.pass_identity}%;
            Failed = no significant hit. hsp60 assignment is indicative at cluster level;
            confirm species identity with whole-genome fastANI analysis.</p>
        </div>

        <div class="report-section">
            <h2>Contig Breakdown</h2>
            <table class="stat-table">
                <thead><tr><th>Contig</th><th>Status</th><th>Cluster</th><th>% Identity</th><th>Assembly</th></tr></thead>
                <tbody>{contig_rows}</tbody>
            </table>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - hsp60 Analysis Module</p>
            <p>Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
    </div>

    <script>
        const quotes = [
            {{"text": "The important thing is not to stop questioning. Curiosity has its own reason for existing.", "author": "Albert Einstein"}},
            {{"text": "Science is not only a disciple of reason but also one of romance and passion.", "author": "Stephen Hawking"}},
            {{"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"}},
            {{"text": "The good thing about science is that it's true whether or not you believe in it.", "author": "Neil deGrasse Tyson"}},
            {{"text": "In science, there are no shortcuts to truth.", "author": "Karl Popper"}},
            {{"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"}},
            {{"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"}},
            {{"text": "Research is what I'm doing when I don't know what I'm doing.", "author": "Wernher von Braun"}},
            {{"text": "The science of today is the technology of tomorrow.", "author": "Edward Teller"}}
        ];
        const quoteContainer = document.getElementById('quoteContainer');
        const quoteText = document.getElementById('quoteText');
        const quoteAuthor = document.getElementById('quoteAuthor');
        function showQuote(quote) {{
            quoteText.textContent = '"' + quote.text + '"';
            quoteAuthor.textContent = '— ' + quote.author;
        }}
        function randomQuote() {{ return quotes[Math.floor(Math.random() * quotes.length)]; }}
        function rotateQuote() {{
            quoteContainer.style.opacity = '0';
            setTimeout(() => {{
                showQuote(randomQuote());
                quoteContainer.style.opacity = '1';
            }}, 500);
        }}
        showQuote(randomQuote());
        setInterval(rotateQuote, 10000);
    </script>
</body>
</html>"""

        with open(report_path, "w", encoding="utf-8") as f:
            f.write(html_content)

    def create_summaries(self, samples: List[Dict], output_dir: Path):
        """Write sample-level and contig-level batch summaries."""
        self.create_tsv_summaries(samples, output_dir)
        self.create_html_summary(samples, output_dir)
        self.create_json_summary(samples, output_dir)

    def create_tsv_summaries(self, samples: List[Dict], output_dir: Path):
        """Write the sample-level and contig-level TSV summaries."""
        summary_file = output_dir / "hsp60_summary.tsv"
        with open(summary_file, "w", encoding="utf-8") as f:
            f.write("\t".join(SAMPLE_TSV_COLUMNS) + "\n")
            for sample in samples:
                best = sample["best"]
                row = [
                    sample["sample"], sample["source"], sample["status"],
                    best["cluster"] if best else "NA",
                    best["sutton"] if best else "NA",
                    best["wu"] if best else "NA",
                    best["identity"] if best else "NA",
                    best["assembly"] if best else "NA",
                    best["sequence"] if best else "NA",
                    str(len(sample["contigs"])),
                ]
                f.write("\t".join(row) + "\n")
        print(f"TSV summary created: {summary_file}")

        contigs_file = output_dir / "hsp60_contigs.tsv"
        with open(contigs_file, "w", encoding="utf-8") as f:
            f.write("\t".join(CONTIG_TSV_COLUMNS) + "\n")
            for sample in samples:
                for contig in sample["contigs"]:
                    row = [
                        sample["sample"], contig["sequence"], contig["status"],
                        contig["cluster"], contig["identity"], contig["assembly"],
                        contig["evalue"], contig["bitscore"],
                    ]
                    f.write("\t".join(row) + "\n")
        print(f"Contigs TSV created: {contigs_file}")

    def create_html_summary(self, samples: List[Dict], output_dir: Path):
        """Write the sample-level HTML summary."""
        summary_file = output_dir / "hsp60_summary.html"

        total = len(samples)
        passed = sum(1 for s in samples if s["status"] == "Pass")
        review = sum(1 for s in samples if s["status"] == "Review")
        failed = total - passed - review
        clusters = {s["best"]["cluster"] for s in samples if s["best"]}

        table_rows = ""
        for sample in samples:
            best = sample["best"]
            status_color = STATUS_COLORS[sample["status"]]
            table_rows += f"""
                        <tr>
                            <td><strong>{sample['sample']}</strong></td>
                            <td style="color: {status_color}; font-weight: bold;">{sample['status']}</td>
                            <td>{best['cluster'] if best else 'NA'}</td>
                            <td>{best['sutton'] if best else 'NA'}</td>
                            <td>{best['wu'] if best else 'NA'}</td>
                            <td>{best['identity'] if best else 'NA'}</td>
                            <td>{best['assembly'] if best else 'NA'}</td>
                            <td>{len(sample['contigs'])}</td>
                        </tr>
"""

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - hsp60 Summary Report</title>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ background: #f8fafc; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; color: #18181b; padding: 20px; min-height: 100vh; }}
        .container {{ max-width: 1800px; margin: 0 auto; }}
        .header {{ background: #0f172a; color: #ffffff; padding: 25px; border-radius: 8px; border-bottom: 4px solid #0f766e; text-align: center; margin-bottom: 25px; }}
        .header h1 {{ font-size: 28px; letter-spacing: 3px; }}
        .header p {{ color: #d4d4d8; margin-top: 6px; font-size: 14px; }}
        .quote-container {{ background: rgba(255, 255, 255, 0.08); border: 1px solid rgba(255, 255, 255, 0.15); padding: 15px 20px; border-radius: 8px; margin-top: 15px; text-align: center; min-height: 70px; display: flex; flex-direction: column; justify-content: center; transition: opacity 0.5s ease-in-out; }}
        .quote-text {{ font-size: 15px; font-style: italic; color: #ffffff; margin-bottom: 6px; }}
        .quote-author {{ font-size: 12px; color: #5eead4; font-weight: bold; }}
        .report-section {{ background: #ffffff; color: #18181b; padding: 25px; border-radius: 8px; margin-bottom: 20px; border: 1px solid #e4e4e7; }}
        .report-section h2 {{ color: #0f172a; border-bottom: 2px solid #0f766e; padding-bottom: 8px; margin-bottom: 18px; font-size: 20px; }}
        .summary-table {{ width: 100%; border-collapse: collapse; margin-top: 20px; font-size: 13px; }}
        .summary-table th {{ background: #0f172a; color: #ffffff; padding: 12px; text-align: left; font-weight: bold; }}
        .summary-table td {{ padding: 10px; border-bottom: 1px solid #e4e4e7; }}
        .summary-table tr:nth-child(even) {{ background-color: #fafafa; }}
        .summary-table tr:hover {{ background-color: #f1f5f9; }}
        .stats-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px; margin-bottom: 20px; }}
        .stat-card {{ background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 15px; border-radius: 6px; text-align: center; }}
        .stat-value {{ font-size: 24px; font-weight: bold; margin-bottom: 5px; }}
        .stat-label {{ font-size: 12px; color: #52525b; }}
        .footer {{ text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }}
        .footer strong {{ color: #ffffff; }}
        .table-container {{ overflow-x: auto; margin: 20px 0; }}
        @media (max-width: 768px) {{ .summary-table {{ font-size: 11px; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>hsp60 Summary Report - Enterobacter cloacae complex</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        <div class="report-section">
            <h2>hsp60 Summary - All Samples</h2>
            <div class="stats-grid">
                <div class="stat-card"><div class="stat-value">{total}</div><div class="stat-label">SAMPLES PROCESSED</div></div>
                <div class="stat-card"><div class="stat-value">{passed}</div><div class="stat-label">PASS</div></div>
                <div class="stat-card"><div class="stat-value">{review}</div><div class="stat-label">REVIEW</div></div>
                <div class="stat-card"><div class="stat-value">{failed}</div><div class="stat-label">FAILED</div></div>
                <div class="stat-card"><div class="stat-value">{len(clusters)}</div><div class="stat-label">UNIQUE CLUSTERS</div></div>
            </div>
            <p><strong>Assignment rate (Pass):</strong> {(passed / total * 100) if total else 0:.1f}%</p>
            <p><strong>Status tiers:</strong> Pass &gt;= {self.pass_identity}% identity;
            Review = {self.blast_identity}-{self.pass_identity}%; Failed = no significant hit.</p>
            <p><strong>Analysis date:</strong> {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
        </div>

        <div class="report-section">
            <h2>Detailed hsp60 Results by Sample</h2>
            <div class="table-container">
                <table class="summary-table">
                    <thead>
                        <tr>
                            <th>Sample</th><th>Status</th><th>Cluster</th>
                            <th>Sutton et al.</th><th>Wu et al.</th>
                            <th>% Identity</th><th>Assembly</th><th>Contigs</th>
                        </tr>
                    </thead>
                    <tbody>
{table_rows}                    </tbody>
                </table>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - hsp60 Summary Report</p>
            <p>Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub" style="color: #5eead4; text-decoration: none; font-weight: bold;">bbeckley-hub</a></p>
        </div>
    </div>

    <script>
        const quotes = [
            {{"text": "The important thing is not to stop questioning. Curiosity has its own reason for existing.", "author": "Albert Einstein"}},
            {{"text": "Science is not only a disciple of reason but also one of romance and passion.", "author": "Stephen Hawking"}},
            {{"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"}},
            {{"text": "The good thing about science is that it's true whether or not you believe in it.", "author": "Neil deGrasse Tyson"}},
            {{"text": "In science, there are no shortcuts to truth.", "author": "Karl Popper"}},
            {{"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"}},
            {{"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"}},
            {{"text": "Research is what I'm doing when I don't know what I'm doing.", "author": "Wernher von Braun"}},
            {{"text": "The science of today is the technology of tomorrow.", "author": "Edward Teller"}}
        ];
        const quoteContainer = document.getElementById('quoteContainer');
        const quoteText = document.getElementById('quoteText');
        const quoteAuthor = document.getElementById('quoteAuthor');
        function showQuote(quote) {{
            quoteText.textContent = '"' + quote.text + '"';
            quoteAuthor.textContent = '— ' + quote.author;
        }}
        function randomQuote() {{ return quotes[Math.floor(Math.random() * quotes.length)]; }}
        function rotateQuote() {{
            quoteContainer.style.opacity = '0';
            setTimeout(() => {{
                showQuote(randomQuote());
                quoteContainer.style.opacity = '1';
            }}, 500);
        }}
        showQuote(randomQuote());
        setInterval(rotateQuote, 10000);
    </script>
</body>
</html>"""

        with open(summary_file, "w", encoding="utf-8") as f:
            f.write(html_content)
        print(f"HTML summary created: {summary_file}")

    def create_json_summary(self, samples: List[Dict], output_dir: Path):
        """Write the batch-level JSON summary with sample and contig detail."""
        summary_file = output_dir / "hsp60_summary.json"

        total = len(samples)
        passed = sum(1 for s in samples if s["status"] == "Pass")
        review = sum(1 for s in samples if s["status"] == "Review")

        cluster_counts: Dict[str, int] = {}
        for sample in samples:
            if sample["best"]:
                cluster = sample["best"]["cluster"]
                cluster_counts[cluster] = cluster_counts.get(cluster, 0) + 1

        sample_entries = []
        for sample in samples:
            best = sample["best"]
            entry = {
                "sample": sample["sample"],
                "source": sample["source"],
                "status": sample["status"],
                "contigs_tested": len(sample["contigs"]),
                "contigs": [
                    {
                        "contig": c["sequence"],
                        "status": c["status"],
                        "cluster": c["cluster"],
                        "identity": c["identity"],
                        "assembly": c["assembly"],
                        "evalue": c["evalue"],
                        "bitscore": c["bitscore"],
                    }
                    for c in sample["contigs"]
                ],
            }
            if best:
                entry.update({
                    "cluster": best["cluster"],
                    "sutton_taxon": best["sutton"],
                    "wu_taxon": best["wu"],
                    "identity": best["identity"],
                    "assembly": best["assembly"],
                    "assigned_contig": best["sequence"],
                    "reference_header": best["reference_header"],
                })
            if sample.get("error"):
                entry["error"] = sample["error"]
            sample_entries.append(entry)

        json_summary = {
            "metadata": {
                "tool": "Enteroscope hsp60 Analysis",
                "version": "2.0.0",
                "database": str(self.database),
                "blast_identity_threshold": self.blast_identity,
                "pass_identity_threshold": self.pass_identity,
                "analysis_date": datetime.now().isoformat(),
                "total_samples": total,
            },
            "statistics": {
                "total_samples": total,
                "passed_samples": passed,
                "review_samples": review,
                "failed_samples": total - passed - review,
                "assignment_rate": (passed / total * 100) if total else 0,
                "unique_clusters": len(cluster_counts),
                "cluster_distribution": dict(
                    sorted(cluster_counts.items(), key=lambda x: x[1], reverse=True)
                ),
            },
            "samples": sample_entries,
        }

        with open(summary_file, "w", encoding="utf-8") as f:
            json.dump(json_summary, f, indent=2)
        print(f"JSON summary created: {summary_file}")


def main():
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Enteroscope hsp60 Module - sample-level BLAST-based hsp60 cluster assignment"
    )
    parser.add_argument("-i", "--input", required=True, help="Input FASTA file or directory (one sample per file)")
    parser.add_argument("-o", "--output-dir", required=True, help="Output directory")
    parser.add_argument("-d", "--database", default=str(DEFAULT_DATABASE), help="Reference database FASTA")
    parser.add_argument("--identity", type=float, default=DEFAULT_BLAST_IDENTITY,
                        help="Minimum BLAST percent identity to report a hit (default: 90)")
    parser.add_argument("--pass-identity", type=float, default=DEFAULT_PASS_IDENTITY,
                        help="Identity at or above which a sample passes (default: 95)")
    parser.add_argument("-t", "--threads", type=int, default=4, help="Number of BLAST threads")

    args = parser.parse_args()

    try:
        analyzer = EnteroscopeHSP60Analyzer(
            database=Path(args.database),
            blast_identity=args.identity,
            pass_identity=args.pass_identity,
            threads=args.threads,
        )
    except (FileNotFoundError, RuntimeError, ValueError) as e:
        print(str(e))
        sys.exit(1)

    samples = analyzer.run(args.input, Path(args.output_dir))
    passed = sum(1 for s in samples if s["status"] == "Pass")
    review = sum(1 for s in samples if s["status"] == "Review")
    print(f"\nCompleted: {len(samples)} samples - {passed} Pass, {review} Review, "
          f"{len(samples) - passed - review} Failed")


if __name__ == "__main__":
    main()