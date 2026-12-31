#!/usr/bin/env python3
"""
Enteroscope MLST Module - sequence type assignment with HTML reports.

Per-sample output (1 file each):
    <sample>/mlst_report.html

Batch-level outputs:
    mlst_summary.tsv
    mlst_summary.html
    mlst_summary.json

Plain and gzip-compressed (.gz) input files are supported; compressed files
are decompressed to temporary storage before analysis.
"""

import argparse
import atexit
import glob
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Dict, List

DEFAULT_SCHEME = "ecloacae"
INVALID_ST_VALUES = {"", "-", "ND", "UNKNOWN"}


class EnteroscopeMLSTAnalyzer:
    """Assign sequence types from FASTA assemblies using the CGE mlst tool."""

    def __init__(self, database_dir: Path, script_dir: Path):
        """Initialize the analyzer.

        Args:
            database_dir: Directory containing blast/ and pubmlst/ scheme data.
                Can be overridden with the ENTEROSCOPE_MLST_DB environment variable.
            script_dir: Directory containing the 'mlst' executable script.
        """
        env_db = os.environ.get("ENTEROSCOPE_MLST_DB")
        if env_db:
            database_dir = Path(env_db)
        self.database_dir = database_dir
        self.script_dir = script_dir
        self.mlst_bin = script_dir / "mlst"
        self._temp_files: List[str] = []
        atexit.register(self._cleanup_temp_files)

    @staticmethod
    def _sample_stem(filename: str) -> str:
        """Return the sample name without compression or FASTA extensions."""
        name = filename[:-3] if filename.endswith(".gz") else filename
        return Path(name).stem

    @staticmethod
    def _st_display(result: Dict) -> str:
        """Return 'ST<number>' for a passed assignment, otherwise 'ND'."""
        if result.get("status") == "Pass":
            return f"ST{result.get('st', 'ND')}"
        return "ND"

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

    def _cleanup_temp_files(self) -> None:
        """Remove all remaining temporary files at process exit."""
        for tmp_path in list(self._temp_files):
            self._release_temp_file(tmp_path)

    def find_fasta_files(self, input_path: str) -> List[Path]:
        """Return a sorted list of unique sequence files matching the input path."""
        if os.path.isfile(input_path):
            return [Path(input_path)]

        patterns = [
            input_path,
            f"{input_path}/*.fna", f"{input_path}/*.fasta",
            f"{input_path}/*.fa", f"{input_path}/*.fn",
            f"{input_path}/*.fna.gz", f"{input_path}/*.fasta.gz",
            f"{input_path}/*.fa.gz",
        ]

        files = []
        for pat in patterns:
            for fname in glob.glob(pat):
                path = Path(fname)
                if path.is_file():
                    files.append(path)
        return sorted(set(files))

    def run_mlst_single(self, input_file: Path, output_dir: Path,
                        scheme: str = DEFAULT_SCHEME) -> Dict:
        """Run MLST on a single file and write the per-sample HTML report."""
        print(f"Processing: {input_file.name}")
        sample_out = output_dir / self._sample_stem(input_file.name)
        sample_out.mkdir(parents=True, exist_ok=True)

        tmp_input = None
        try:
            if input_file.name.endswith(".gz"):
                tmp_input = self._decompress_gzip(str(input_file))
                analysis_input = tmp_input
            else:
                analysis_input = str(input_file)

            cmd = [
                "perl", str(self.mlst_bin),
                analysis_input,
                "--scheme", scheme,
                "--csv",
                "--nopath",
            ]

            env = os.environ.copy()
            env["MLST_DATADIR"] = str(self.database_dir)

            result = subprocess.run(cmd, capture_output=True, text=True, check=True, env=env)
            mlst_results = self.parse_mlst_csv(result.stdout, input_file.name, scheme)
            self.generate_output_files(mlst_results, sample_out)

            print(f"Completed: {input_file.name} -> "
                  f"{self._st_display(mlst_results)} ({mlst_results['status']})")
            return mlst_results

        except (subprocess.CalledProcessError, FileNotFoundError, OSError) as e:
            print(f"MLST failed for {input_file.name}: {e}")
            error_result = self.get_fallback_results(input_file.name, scheme, str(e))
            self.generate_output_files(error_result, sample_out)
            return error_result
        finally:
            if tmp_input:
                self._release_temp_file(tmp_input)

    def parse_mlst_csv(self, stdout: str, sample_name: str,
                       scheme: str = DEFAULT_SCHEME) -> Dict:
        """Parse the comma-separated mlst output into a result dictionary.

        The assignment status is 'Pass' when a valid sequence type is reported
        and 'Failed' otherwise.
        """
        lines = [line for line in stdout.strip().split("\n") if line.strip()]
        result_line = None
        for line in reversed(lines):
            if "," in line and not line.startswith("["):
                result_line = line.strip()
                break

        if not result_line:
            return self.get_empty_results(sample_name, scheme)

        parts = result_line.split(",")
        if len(parts) < 3:
            return self.get_empty_results(sample_name, scheme)

        st = parts[2].strip()
        alleles: Dict[str, str] = {}
        ordered_alleles: List[str] = []
        for allele_str in parts[3:]:
            if "(" in allele_str and ")" in allele_str:
                gene = allele_str.split("(")[0].strip()
                allele = allele_str.split("(")[1].rstrip(")").strip()
                alleles[gene] = allele
                ordered_alleles.append(allele)

        passed = st not in INVALID_ST_VALUES

        return {
            "sample": sample_name,
            "st": st if passed else "ND",
            "scheme": scheme,
            "alleles": alleles,
            "allele_profile": "-".join(ordered_alleles),
            "status": "Pass" if passed else "Failed",
        }

    def get_empty_results(self, sample_name: str, scheme: str = DEFAULT_SCHEME) -> Dict:
        """Return a failed result structure when no CSV line can be parsed."""
        return {
            "sample": sample_name,
            "st": "ND",
            "scheme": scheme,
            "alleles": {},
            "allele_profile": "",
            "status": "Failed",
        }

    def get_fallback_results(self, sample_name: str, scheme: str,
                             error: str) -> Dict:
        """Return a failed result structure when the mlst run itself fails."""
        result = self.get_empty_results(sample_name, scheme)
        result["error"] = error
        return result

    def generate_output_files(self, mlst_results: Dict, output_dir: Path):
        """Write the per-sample HTML report."""
        self.generate_html_report(mlst_results, output_dir)

    def generate_html_report(self, mlst_results: Dict, output_dir: Path):
        """Write the per-sample MLST HTML report."""
        sample = mlst_results["sample"]
        scheme = mlst_results["scheme"]
        status = mlst_results["status"]
        passed = status == "Pass"
        status_color = "#15803d" if passed else "#b91c1c"
        st_display = self._st_display(mlst_results)

        failure_banner = ""
        if not passed:
            failure_banner = f"""
        <div class="report-section" style="border-left: 4px solid #b91c1c; background: #fef2f2;">
            <h2 style="color: #b91c1c; border-bottom: 2px solid #b91c1c;">MLST Assignment Failed</h2>
            <p style="color: #7f1d1d;">
                No sequence type could be assigned for this sample. Possible reasons include
                novel or unregistered alleles, an incomplete assembly, or a non-typeable isolate.
            </p>
            {f'<p style="color: #7f1d1d;"><strong>Error:</strong> {mlst_results["error"]}</p>' if mlst_results.get("error") else ''}
        </div>
"""

        alleles_html = ""
        for gene, allele in mlst_results.get("alleles", {}).items():
            alleles_html += f"""
                <div class="metric-card" style="text-align: center;">
                    <div class="metric-label">{gene}</div>
                    <div class="metric-value">{allele}</div>
                </div>
"""

        allele_profile = mlst_results.get("allele_profile", "") or "Not available"

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - MLST Report</title>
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
        .allele-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(150px, 1fr)); gap: 15px; margin-top: 15px; }}
        .profile-box {{ background: #f8fafc; padding: 15px; border-radius: 8px; margin: 15px 0; border-left: 4px solid #0f766e; }}
        .footer {{ text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }}
        .footer strong {{ color: #ffffff; }}
        @media (max-width: 768px) {{ .metrics-grid {{ grid-template-columns: 1fr; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>MLST Report - Enterobacter cloacae complex</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        {failure_banner}

        <div class="report-section">
            <h2>Sample Information</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Sample Name</div><div class="metric-value">{sample}</div></div>
                <div class="metric-card"><div class="metric-label">Analysis Date</div><div class="metric-value">{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</div></div>
                <div class="metric-card"><div class="metric-label">MLST Scheme</div><div class="metric-value">{scheme}</div></div>
            </div>
        </div>

        <div class="report-section">
            <h2>MLST Typing Result</h2>
            <div class="metrics-grid">
                <div class="metric-card">
                    <div class="metric-label">Sequence Type</div>
                    <div class="metric-value">{st_display}</div>
                </div>
                <div class="metric-card">
                    <div class="metric-label">Assignment Status</div>
                    <div class="metric-value" style="color: {status_color};">{status}</div>
                </div>
            </div>

            <h3>Allele Profile</h3>
            <div class="profile-box">
                <code style="font-size: 16px; color: #0f172a; font-weight: bold;">{allele_profile}</code>
            </div>

            <h3>Individual Alleles</h3>
            <div class="allele-grid">
                {alleles_html if alleles_html else '<p style="color: #52525b;">No alleles resolved.</p>'}
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - MLST Analysis Module</p>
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

        with open(output_dir / "mlst_report.html", "w", encoding="utf-8") as f:
            f.write(html_content)

    def create_mlst_summary(self, all_results: Dict[str, Dict], output_dir: Path):
        """Create TSV, HTML, and JSON summary files for all samples."""
        print("Creating MLST summary files...")
        self.create_mlst_tsv_summary(all_results, output_dir)
        self.create_mlst_html_summary(all_results, output_dir)
        self.create_mlst_json_summary(all_results, output_dir)
        print("MLST summary files created.")

    @staticmethod
    def _all_genes(all_results: Dict[str, Dict]) -> List[str]:
        """Return the sorted union of allele locus names across samples."""
        genes = set()
        for result in all_results.values():
            genes.update(result.get("alleles", {}).keys())
        return sorted(genes)

    def create_mlst_tsv_summary(self, all_results: Dict[str, Dict], output_dir: Path):
        """Write the batch-level TSV summary."""
        summary_file = output_dir / "mlst_summary.tsv"
        genes = self._all_genes(all_results)

        with open(summary_file, "w", encoding="utf-8") as f:
            f.write("Sample\tST\tStatus\tAllele_Profile\t" + "\t".join(genes) + "\n")
            for sample_name, result in all_results.items():
                row = [
                    sample_name,
                    result.get("st", "ND"),
                    result.get("status", "Failed"),
                    result.get("allele_profile", ""),
                ]
                row.extend(result.get("alleles", {}).get(gene, "") for gene in genes)
                f.write("\t".join(row) + "\n")

        print(f"TSV summary created: {summary_file}")

    def create_mlst_html_summary(self, all_results: Dict[str, Dict], output_dir: Path):
        """Write the batch-level HTML summary."""
        summary_file = output_dir / "mlst_summary.html"
        genes = self._all_genes(all_results)

        total_samples = len(all_results)
        passed_samples = sum(1 for r in all_results.values() if r.get("status") == "Pass")
        failed_samples = total_samples - passed_samples
        assignment_rate = (passed_samples / total_samples * 100) if total_samples else 0
        unique_sts = {r.get("st") for r in all_results.values() if r.get("status") == "Pass"}

        table_rows = ""
        for sample_name, result in all_results.items():
            status = result.get("status", "Failed")
            status_color = "#15803d" if status == "Pass" else "#b91c1c"
            st_display = self._st_display(result)
            allele_columns = "".join(
                f"<td>{result.get('alleles', {}).get(gene, '')}</td>\n" for gene in genes
            )
            table_rows += f"""
                        <tr>
                            <td><strong>{sample_name}</strong></td>
                            <td style="font-weight: bold;">{st_display}</td>
                            <td style="color: {status_color}; font-weight: bold;">{status}</td>
                            <td style="font-family: 'Courier New', monospace;">{result.get('allele_profile', '')}</td>
{allele_columns}                        </tr>
"""

        gene_headers = "".join(f"<th>{gene}</th>\n" for gene in genes)

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - MLST Summary Report</title>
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
            <p>MLST Summary Report - Enterobacter cloacae complex</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        <div class="report-section">
            <h2>MLST Summary - All Samples</h2>
            <div class="stats-grid">
                <div class="stat-card"><div class="stat-value">{total_samples}</div><div class="stat-label">SAMPLES PROCESSED</div></div>
                <div class="stat-card"><div class="stat-value">{passed_samples}</div><div class="stat-label">ASSIGNMENT PASSED</div></div>
                <div class="stat-card"><div class="stat-value">{failed_samples}</div><div class="stat-label">ASSIGNMENT FAILED</div></div>
                <div class="stat-card"><div class="stat-value">{len(unique_sts)}</div><div class="stat-label">UNIQUE STs</div></div>
                <div class="stat-card"><div class="stat-value">{len(genes)}</div><div class="stat-label">MLST LOCI</div></div>
            </div>
            <p><strong>Assignment rate:</strong> {assignment_rate:.1f}%</p>
            <p><strong>Analysis date:</strong> {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
        </div>

        <div class="report-section">
            <h2>Detailed MLST Results</h2>
            <div class="table-container">
                <table class="summary-table">
                    <thead>
                        <tr>
                            <th>Sample</th><th>ST</th><th>Status</th><th>Allele Profile</th>
{gene_headers}                        </tr>
                    </thead>
                    <tbody>
{table_rows}                    </tbody>
                </table>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - MLST Summary Report</p>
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

    def create_mlst_json_summary(self, all_results: Dict[str, Dict], output_dir: Path):
        """Write the batch-level JSON summary."""
        summary_file = output_dir / "mlst_summary.json"
        genes = self._all_genes(all_results)

        total_samples = len(all_results)
        passed_samples = sum(1 for r in all_results.values() if r.get("status") == "Pass")

        st_counts: Dict[str, int] = {}
        for result in all_results.values():
            if result.get("status") == "Pass":
                st = result.get("st", "ND")
                st_counts[st] = st_counts.get(st, 0) + 1

        samples = {}
        for sample_name, result in all_results.items():
            entry = {
                "sequence_type": result.get("st", "ND"),
                "status": result.get("status", "Failed"),
                "scheme": result.get("scheme", DEFAULT_SCHEME),
                "alleles": result.get("alleles", {}),
                "allele_profile": result.get("allele_profile", ""),
            }
            if result.get("error"):
                entry["error"] = result["error"]
            samples[sample_name] = entry

        st_summary = {}
        for result in all_results.values():
            if result.get("status") != "Pass":
                continue
            st = result.get("st", "ND")
            entry = st_summary.setdefault(st, {"samples": [], "count": 0, "allele_profiles": set()})
            entry["samples"].append(result["sample"])
            entry["count"] += 1
            entry["allele_profiles"].add(result.get("allele_profile", ""))
        for entry in st_summary.values():
            entry["allele_profiles"] = sorted(entry["allele_profiles"])

        json_summary = {
            "metadata": {
                "tool": "Enteroscope MLST Analysis",
                "version": "1.0.0",
                "scheme": DEFAULT_SCHEME,
                "analysis_date": datetime.now().isoformat(),
                "total_samples": total_samples,
            },
            "statistics": {
                "total_samples": total_samples,
                "passed_samples": passed_samples,
                "failed_samples": total_samples - passed_samples,
                "assignment_rate": (passed_samples / total_samples * 100) if total_samples else 0,
                "unique_sts": len(st_counts),
                "st_distribution": dict(sorted(st_counts.items(), key=lambda x: x[1], reverse=True)),
                "loci_detected": genes,
                "most_common_st": max(st_counts.items(), key=lambda x: x[1])[0] if st_counts else "None",
            },
            "samples": samples,
            "summary_by_st": st_summary,
        }

        with open(summary_file, "w", encoding="utf-8") as f:
            json.dump(json_summary, f, indent=2)

        print(f"JSON summary created: {summary_file}")

    def run_mlst_batch(self, input_path: str, output_dir: Path,
                       scheme: str = DEFAULT_SCHEME) -> Dict[str, Dict]:
        """Run MLST analysis for multiple files and write batch summaries."""
        print("Searching for sequence files...")
        fasta_files = self.find_fasta_files(input_path)

        if not fasta_files:
            print("No sequence files found.")
            return {}

        print(f"Found {len(fasta_files)} sequence files")

        results = {}
        for fasta_file in fasta_files:
            result = self.run_mlst_single(fasta_file, output_dir, scheme)
            results[fasta_file.name] = result

        self.create_mlst_summary(results, output_dir)
        return results


def update_mlst_database(db_dir: Path, script_dir: Path) -> bool:
    """Download the PubMLST database and retain only the ECC scheme.

    Runs mlstdb in a temporary directory, copies the ecloacae scheme and the
    BLAST database into db_dir, removes all other schemes, and rebuilds the
    BLAST database when the helper script is available.
    """
    if not shutil.which("mlstdb"):
        print("'mlstdb' not found. Install with: pip install mlstdb")
        print("Then authenticate: mlstdb connect --db pubmlst --api-key <key>")
        return False

    db_dir.mkdir(parents=True, exist_ok=True)
    temp_dir = Path(tempfile.mkdtemp(prefix="enteroscope_mlst_update_"))
    print(f"Temporary download directory: {temp_dir}")

    try:
        print("Running mlstdb update (full download, may take 10-20 minutes)...")
        result = subprocess.run(
            ["mlstdb", "update"],
            input="y\n",
            text=True,
            cwd=temp_dir,
            env=os.environ.copy(),
        )

        if result.returncode != 0:
            print(f"mlstdb update failed with exit code {result.returncode}")
            return False

        scheme_src = temp_dir / "pubmlst" / DEFAULT_SCHEME
        if not scheme_src.exists():
            available = [p.name for p in (temp_dir / "pubmlst").iterdir() if p.is_dir()]
            print(f"Scheme '{DEFAULT_SCHEME}' not found in downloaded data.")
            print(f"Available schemes: {available}")
            return False

        target_pubmlst = db_dir / "pubmlst"
        target_pubmlst.mkdir(parents=True, exist_ok=True)
        target_scheme = target_pubmlst / DEFAULT_SCHEME
        if target_scheme.exists():
            shutil.rmtree(target_scheme)
        shutil.copytree(scheme_src, target_scheme)
        print(f"Copied '{DEFAULT_SCHEME}' scheme to {target_scheme}")

        blast_src = temp_dir / "blast"
        if blast_src.exists():
            target_blast = db_dir / "blast"
            if target_blast.exists():
                shutil.rmtree(target_blast)
            shutil.copytree(blast_src, target_blast)
            print(f"Copied BLAST database to {target_blast}")

        removed = 0
        for item in target_pubmlst.iterdir():
            if item.is_dir() and item.name != DEFAULT_SCHEME:
                shutil.rmtree(item)
                removed += 1
                print(f"Removed scheme: {item.name}")
        print(f"Removed {removed} non-ECC schemes." if removed else "No extra schemes to remove.")

        rebuild_script = script_dir.parent / "scripts" / "mlst-make_blast_db"
        if rebuild_script.exists():
            print("Rebuilding BLAST database...")
            rebuild_env = os.environ.copy()
            rebuild_env["MLST_DATADIR"] = str(db_dir)
            try:
                subprocess.run(
                    ["perl", str(rebuild_script)],
                    check=True,
                    cwd=str(script_dir.parent),
                    env=rebuild_env,
                )
                print("BLAST database rebuilt successfully.")
            except subprocess.CalledProcessError as e:
                print(f"BLAST rebuild failed ({e}); the mlstdb download already")
                print("produced a blast/ directory, so analysis can still proceed.")
        else:
            print(f"mlst-make_blast_db not found at {rebuild_script}")
            print("The mlstdb download already produced a blast/ directory;")
            print("rebuild manually if you see errors.")

        print(f"MLST database updated and pruned to '{DEFAULT_SCHEME}' in {db_dir}")
        return True

    except Exception as e:
        print(f"Update failed: {e}")
        return False
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)
        print(f"Removed temporary directory: {temp_dir}")


def main():
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description="Enteroscope Modular MLST Analyzer")
    parser.add_argument("-i", "--input", help="Input FASTA file or directory (supports wildcards)")
    parser.add_argument("-o", "--output-dir", help="Output directory")
    parser.add_argument("-db", "--database-dir", required=True, help="Database directory")
    parser.add_argument("-sc", "--script-dir", required=True, help="Script directory (contains mlst binary)")
    parser.add_argument("-s", "--scheme", default=DEFAULT_SCHEME, help=f"MLST scheme (default: {DEFAULT_SCHEME})")
    parser.add_argument("--batch", action="store_true", help="Process multiple files")
    parser.add_argument("--update-db", action="store_true", help="Update the ECC MLST database and exit")

    args = parser.parse_args()

    db_dir = Path(args.database_dir)
    script_dir = Path(args.script_dir)

    if args.update_db:
        success = update_mlst_database(db_dir, script_dir)
        sys.exit(0 if success else 1)

    if not args.input or not args.output_dir:
        parser.error("When not using --update-db, -i and -o are required.")

    analyzer = EnteroscopeMLSTAnalyzer(db_dir, script_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if args.batch:
        results = analyzer.run_mlst_batch(args.input, output_dir, args.scheme)
        print(f"Batch MLST completed. Processed {len(results)} samples")
    else:
        input_file = Path(args.input)
        if input_file.exists():
            result = analyzer.run_mlst_single(input_file, output_dir, args.scheme)
            print(f"MLST completed for {input_file.name}: {analyzer._st_display(result)}")
        else:
            print(f"Input file not found: {args.input}")


if __name__ == "__main__":
    main()
