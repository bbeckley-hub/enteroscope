#!/usr/bin/env python3
"""
Enteroscope FASTA QC - assembly quality control with HTML reports and
fastANI species confirmation for the Enterobacter cloacae complex.

Per-sample output (1 file each):
    <sample>/<sample>_fasta_qc_report.html  (only for samples that pass or have unknown species status)

Batch-level outputs:
    FASTA_QC_summary.tsv              (with ECC Confirmed = Yes / No / NA - full audit)
    FASTA_QC_summary.json             (full audit)
    FASTA_QC_summary.html             (only passing samples + count-only note about exclusions)
    FASTA_QC_species_passed.txt       (filenames that pass species check -> forward)
    FASTA_QC_species_excluded.txt     (filenames that explicitly fail species check)

Plain and gzip-compressed (.gz) query files and reference genomes are supported;
compressed files are decompressed to temporary storage automatically.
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
import statistics
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction


class EnteroscopeFASTAQC:
    """Assembly QC for Enterobacter cloacae complex samples with fastANI species confirmation."""

    def __init__(self, cpus: int = None, ref_dir: str = None):
        self.logger = self._setup_logging()
        self.metadata = {
            "tool_name": "Enteroscope FASTA QC Analysis",
            "version": "1.2.0",
            "authors": ["Brown Beckley"],
            "email": "brownbeckley94@gmail.com",
            "github": "https://github.com/bbeckley-hub",
            "affiliation": "University of Ghana Medical School - Department of Medical Biochemistry",
            "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "biopython_version": self._get_biopython_version(),
        }
        self.thresholds = {
            "gc_normal": (52.0, 60.0),
            "genome_size": (4200000, 5800000),
            "short_seq": 100,
            "long_seq": 1000000,
            "max_n_run": 100,
            "max_homopolymer": 20,
            "ambiguous_critical": 5.0,
            "ambiguous_warning": 1.0,
            "ani_species": 95.0,
            "ani_contamination": 90.0,
            "ani_gap": 5.0,
        }
        self.cpus = cpus or os.cpu_count() or 1
        self._temp_files: List[str] = []
        atexit.register(self._cleanup_temp_files)

        if ref_dir is None:
            ref_dir = Path(__file__).resolve().parent / "ref_db"
        self.ref_dir = Path(ref_dir)
        self.species_refs = self._load_references()

        if self.species_refs and not any(self._is_target_species(sp) for sp in self.species_refs):
            self.logger.warning(
                "No Enterobacter cloacae complex reference detected in ref_db/. "
                "Species check will flag ALL samples as non-ECC. "
                "Add enterobacter_*.fna references to ref_db/ to correct this."
            )

    def _setup_logging(self) -> logging.Logger:
        """Configure module logging."""
        logging.basicConfig(
            level=logging.INFO,
            format="%(asctime)s - %(levelname)s - %(message)s",
        )
        return logging.getLogger(__name__)

    def _get_biopython_version(self) -> str:
        """Return the installed Biopython version, or 'Unknown'."""
        try:
            import Bio

            return Bio.__version__
        except Exception:
            return "Unknown"

    def _load_references(self) -> Dict[str, Path]:
        """Load reference genomes from ref_dir (*.fna or *.fna.gz files named by species)."""
        refs: Dict[str, Path] = {}
        if not self.ref_dir.exists():
            self.logger.warning(f"Reference directory {self.ref_dir} not found. Species check disabled.")
            return refs
        candidates = sorted(
            set(self.ref_dir.glob("*.fna")) | set(self.ref_dir.glob("*.fna.gz"))
        )
        for f in candidates:
            name = f.name[:-3] if f.name.endswith(".gz") else f.name
            species = " ".join(Path(name).stem.replace("_", " ").split()).title()
            refs[species] = Path(self._decompress_gzip(str(f))) if f.suffix == ".gz" else f
        if refs:
            self.logger.info(
                f"Loaded {len(refs)} reference genomes for species check: {', '.join(refs.keys())}"
            )
        return refs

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

    def _is_target_species(self, species_name: str) -> bool:
        """Return True if the reference name denotes an Enterobacter cloacae complex member."""
        return "enterobacter" in species_name.lower()

    @staticmethod
    def _species_status(species_check: Optional[Dict]) -> str:
        """Return 'Yes', 'No', or 'NA' for the species confirmation status.

        - 'Yes': best match is an ECC member AND ANI >= 95%
        - 'No' : ANI check ran and the sample did NOT pass
        - 'NA' : ANI check could not run (fastANI missing, ref_db empty,
                 or an error occurred) - no determination can be made
        """
        if not species_check or "error" in species_check:
            return "NA"
        return "Yes" if species_check.get("passed", False) else "No"

    def _run_species_ani(self, query_fasta: str, threads: int = 4) -> Optional[Dict]:
        """Run fastANI against all references and return the best match.

        Only an ECC member with ANI >= 95% passes. Contamination is flagged when the
        second best hit is (a) not an ECC member, (b) > 90% ANI, and (c) within 5% of
        the best hit.
        """
        if not self.species_refs:
            return None

        results = []
        for species, ref_path in self.species_refs.items():
            tmp_fd, tmp_path = tempfile.mkstemp(suffix=".txt")
            os.close(tmp_fd)
            try:
                cmd = [
                    "fastANI", "-q", query_fasta, "-r", str(ref_path),
                    "-o", tmp_path, "-t", str(threads),
                ]
                subprocess.run(cmd, capture_output=True, text=True, check=True)
                with open(tmp_path, "r") as fh:
                    line = fh.readline().strip()
                    if line:
                        parts = line.split("\t")
                        if len(parts) >= 3:
                            try:
                                ani = float(parts[2])
                                results.append((species, ani))
                            except ValueError:
                                self.logger.warning(f"Could not parse ANI from line: {line}")
            except subprocess.CalledProcessError:
                self.logger.warning(f"fastANI failed for {Path(query_fasta).name} vs {species}")
            except FileNotFoundError:
                self.logger.error("fastANI executable not found on PATH. Species check disabled.")
                return None
            finally:
                try:
                    os.remove(tmp_path)
                except OSError:
                    pass

        if not results:
            return None

        results.sort(key=lambda x: x[1], reverse=True)
        best_species, best_ani = results[0]
        second_species = results[1][0] if len(results) > 1 else None
        second_ani = results[1][1] if len(results) > 1 else None

        passed = best_ani >= self.thresholds["ani_species"] and self._is_target_species(best_species)

        contamination = False
        if second_ani and second_ani > self.thresholds["ani_contamination"]:
            if (best_ani - second_ani) < self.thresholds["ani_gap"]:
                if not self._is_target_species(second_species):
                    contamination = True

        return {
            "best_match": best_species,
            "ani_percent": round(best_ani, 2),
            "passed": passed,
            "contamination_suspected": contamination,
            "second_best_match": second_species,
            "second_best_ani": round(second_ani, 2) if second_ani is not None else None,
            "all_matches": {sp: round(ani, 2) for sp, ani in results},
        }

    def analyze_file(self, fasta_file: str) -> Dict[str, Any]:
        """Compute assembly QC metrics and the fastANI species check for one FASTA file.

        Gzip-compressed inputs are decompressed to a temporary file first, because
        neither Biopython nor fastANI reads .gz directly.
        """
        tmp_query = None
        try:
            if fasta_file.endswith(".gz"):
                tmp_query = self._decompress_gzip(fasta_file)
                input_path = tmp_query
            else:
                input_path = fasta_file

            self.logger.info(f"Analyzing {os.path.basename(fasta_file)}...")

            sequences = list(SeqIO.parse(input_path, "fasta"))
            if not sequences:
                return {
                    "filename": os.path.basename(fasta_file),
                    "filepath": fasta_file,
                    "status": "error",
                    "error": "No sequences found",
                }

            seq_lengths = [len(seq) for seq in sequences]
            total_length = sum(seq_lengths)
            sorted_lengths = sorted(seq_lengths, reverse=True)

            n50 = self._calculate_nx(sorted_lengths, total_length, 50)
            n75 = self._calculate_nx(sorted_lengths, total_length, 75)
            n90 = self._calculate_nx(sorted_lengths, total_length, 90)

            l50 = self._calculate_lx(sorted_lengths, total_length, 50)
            l75 = self._calculate_lx(sorted_lengths, total_length, 75)
            l90 = self._calculate_lx(sorted_lengths, total_length, 90)

            base_counts = Counter()
            gc_contents = []
            for seq in sequences:
                seq_str = str(seq.seq).upper()
                base_counts.update(seq_str)
                gc_contents.append(gc_fraction(seq_str) * 100)

            total_bases = sum(base_counts.values())

            a_count = base_counts.get("A", 0)
            t_count = base_counts.get("T", 0)
            g_count = base_counts.get("G", 0)
            c_count = base_counts.get("C", 0)

            a_percent = (a_count / total_bases) * 100 if total_bases > 0 else 0
            t_percent = (t_count / total_bases) * 100 if total_bases > 0 else 0
            g_percent = (g_count / total_bases) * 100 if total_bases > 0 else 0
            c_percent = (c_count / total_bases) * 100 if total_bases > 0 else 0
            gc_percent = g_percent + c_percent
            at_percent = a_percent + t_percent

            ambiguous_bases = sum(
                base_counts.get(b, 0) for b in ["N", "Y", "R", "W", "S", "K", "M", "B", "D", "H", "V"]
            )
            ambiguous_percent = (ambiguous_bases / total_bases) * 100 if total_bases > 0 else 0

            sequences_with_n = sum(1 for seq in sequences if "N" in str(seq.seq).upper())
            total_n_bases = base_counts.get("N", 0)

            max_n_run = 0
            n_runs = []
            for seq in sequences:
                seq_str = str(seq.seq).upper()
                for match in re.finditer(r"N+", seq_str):
                    run_len = len(match.group())
                    n_runs.append(run_len)
                    if run_len > max_n_run:
                        max_n_run = run_len

            homopolymers = []
            for seq in sequences:
                seq_str = str(seq.seq).upper()
                for base in ["A", "T", "G", "C"]:
                    for match in re.finditer(f"{base}+", seq_str):
                        if len(match.group()) > 4:
                            homopolymers.append({
                                "base": base,
                                "length": len(match.group()),
                                "position": match.start(),
                            })

            max_homopolymer = max([h["length"] for h in homopolymers]) if homopolymers else 0

            seen = set()
            duplicate_sequences = 0
            for seq in sequences:
                seq_str = str(seq.seq).upper()
                if seq_str in seen:
                    duplicate_sequences += 1
                else:
                    seen.add(seq_str)

            short_sequences = sum(1 for length in seq_lengths if length < self.thresholds["short_seq"])
            long_sequences = sum(1 for length in seq_lengths if length > self.thresholds["long_seq"])

            length_distribution = self._create_length_bins(seq_lengths)
            ecc_status = self._check_ecc_specific(gc_percent, total_length, seq_lengths)

            species_result = self._run_species_ani(input_path, self.cpus)
            species_check = species_result if species_result else {"error": "Species check not available"}

            results = {
                "filename": os.path.basename(fasta_file),
                "filepath": fasta_file,
                "file_size_mb": os.path.getsize(input_path) / (1024 ** 2),
                "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                "status": "success",
                "total_sequences": len(sequences),
                "total_length": total_length,
                "total_bases": total_bases,
                "longest_sequence": max(seq_lengths),
                "shortest_sequence": min(seq_lengths),
                "mean_length": statistics.mean(seq_lengths) if seq_lengths else 0,
                "median_length": statistics.median(seq_lengths) if seq_lengths else 0,
                "n50": n50,
                "n75": n75,
                "n90": n90,
                "l50": l50,
                "l75": l75,
                "l90": l90,
                "gc_percent": gc_percent,
                "at_percent": at_percent,
                "a_percent": a_percent,
                "t_percent": t_percent,
                "g_percent": g_percent,
                "c_percent": c_percent,
                "ambiguous_percent": ambiguous_percent,
                "sequences_with_n": sequences_with_n,
                "total_n_bases": total_n_bases,
                "max_n_run": max_n_run,
                "homopolymers_count": len(homopolymers),
                "max_homopolymer": max_homopolymer,
                "duplicate_sequences": duplicate_sequences,
                "short_sequences": short_sequences,
                "long_sequences": long_sequences,
                "gc_distribution": {
                    "mean": statistics.mean(gc_contents) if gc_contents else 0,
                    "median": statistics.median(gc_contents) if gc_contents else 0,
                    "min": min(gc_contents) if gc_contents else 0,
                    "max": max(gc_contents) if gc_contents else 0,
                },
                "length_distribution": length_distribution,
                "base_counts": dict(base_counts),
                "n_runs": n_runs,
                "ecc_status": ecc_status,
                "species_check": species_check,
                "species_status": self._species_status(species_check),
                "warnings": self._generate_warnings(
                    gc_percent, ambiguous_percent, max_n_run, max_homopolymer,
                    short_sequences, long_sequences, duplicate_sequences, len(sequences),
                    ecc_status, species_result,
                ),
            }

            self.logger.info(
                f"{os.path.basename(fasta_file)}: {len(sequences)} sequences, "
                f"{total_length:,} bp, N50: {n50:,}, GC: {gc_percent:.1f}%, "
                f"Species: {results['species_status']}"
            )
            return results

        except Exception as e:
            self.logger.error(f"Error analyzing {fasta_file}: {e}")
            return {
                "filename": os.path.basename(fasta_file),
                "status": "error",
                "error": str(e),
            }
        finally:
            if tmp_query:
                self._release_temp_file(tmp_query)

    def _check_ecc_specific(self, gc_percent: float, total_length: int,
                            seq_lengths: List[int]) -> Dict:
        """Check assembly characteristics expected for the Enterobacter cloacae complex."""
        low_size, high_size = self.thresholds["genome_size"]
        genome_size_ok = low_size <= total_length <= high_size
        gc_low, gc_high = self.thresholds["gc_normal"]
        gc_ok = gc_low <= gc_percent <= gc_high

        if len(seq_lengths) <= 100:
            assembly_quality = "Good" if len(seq_lengths) <= 50 else "Moderate"
        else:
            assembly_quality = "Fragmented"

        return {
            "genome_size_mbp": total_length / 1000000,
            "genome_size_status": "Normal" if genome_size_ok else "Atypical",
            "gc_status": "Normal" if gc_ok else "Atypical",
            "assembly_quality": assembly_quality,
            "contig_count": len(seq_lengths),
            "expected_gc_range": f"{gc_low:.0f}-{gc_high:.0f}%",
            "expected_genome_size": "4.5-5.5 Mbp",
        }

    def _calculate_nx(self, sorted_lengths: List[int], total_length: int, x: int) -> int:
        """Return the Nx statistic (length at which cumulative length reaches x%)."""
        if not sorted_lengths:
            return 0
        target = total_length * (x / 100)
        cumulative = 0
        for length in sorted_lengths:
            cumulative += length
            if cumulative >= target:
                return length
        return sorted_lengths[-1]

    def _calculate_lx(self, sorted_lengths: List[int], total_length: int, x: int) -> int:
        """Return the Lx statistic (count of longest sequences making up x% of the assembly)."""
        if not sorted_lengths:
            return 0
        target = total_length * (x / 100)
        cumulative = 0
        for i, length in enumerate(sorted_lengths, 1):
            cumulative += length
            if cumulative >= target:
                return i
        return len(sorted_lengths)

    def _create_length_bins(self, lengths: List[int]) -> Dict[str, int]:
        """Bin sequence lengths into fixed ranges for reporting."""
        bins = {
            "< 100 bp": 0, "100-500 bp": 0, "500-1k bp": 0, "1k-5k bp": 0,
            "5k-10k bp": 0, "10k-50k bp": 0, "50k-100k bp": 0, "100k-500k bp": 0,
            "500k-1M bp": 0, "> 1M bp": 0,
        }
        for length in lengths:
            if length < 100:
                bins["< 100 bp"] += 1
            elif length < 500:
                bins["100-500 bp"] += 1
            elif length < 1000:
                bins["500-1k bp"] += 1
            elif length < 5000:
                bins["1k-5k bp"] += 1
            elif length < 10000:
                bins["5k-10k bp"] += 1
            elif length < 50000:
                bins["10k-50k bp"] += 1
            elif length < 100000:
                bins["50k-100k bp"] += 1
            elif length < 500000:
                bins["100k-500k bp"] += 1
            elif length < 1000000:
                bins["500k-1M bp"] += 1
            else:
                bins["> 1M bp"] += 1
        return bins

    def _generate_warnings(self, gc_percent: float, ambiguous_percent: float,
                           max_n_run: int, max_homopolymer: int,
                           short_sequences: int, long_sequences: int,
                           duplicate_sequences: int, total_sequences: int,
                           ecc_status: Dict,
                           species_result: Optional[Dict] = None) -> List[Dict]:
        """Collect quality warnings for one sample."""
        warnings = []

        low, high = self.thresholds["gc_normal"]
        if gc_percent < low:
            warnings.append({
                "level": "warning",
                "message": f"Low GC content ({gc_percent:.1f}%) - below ECC expected range ({low:.0f}-{high:.0f}%)",
            })
        elif gc_percent > high:
            warnings.append({
                "level": "warning",
                "message": f"High GC content ({gc_percent:.1f}%) - above ECC expected range ({low:.0f}-{high:.0f}%)",
            })

        if ambiguous_percent > self.thresholds["ambiguous_critical"]:
            warnings.append({
                "level": "danger",
                "message": f"High ambiguous bases ({ambiguous_percent:.2f}%) - may indicate poor quality",
            })
        elif ambiguous_percent > self.thresholds["ambiguous_warning"]:
            warnings.append({
                "level": "warning",
                "message": f"Elevated ambiguous bases ({ambiguous_percent:.2f}%)",
            })

        if max_n_run > self.thresholds["max_n_run"]:
            warnings.append({
                "level": "danger",
                "message": f"Very long N-run detected ({max_n_run} bases) - may indicate assembly gaps",
            })
        elif max_n_run > 10:
            warnings.append({
                "level": "warning",
                "message": f"Long N-run detected ({max_n_run} bases)",
            })

        if max_homopolymer > self.thresholds["max_homopolymer"]:
            warnings.append({
                "level": "danger",
                "message": f"Very long homopolymer ({max_homopolymer} bases) - may cause sequencing errors",
            })
        elif max_homopolymer > 10:
            warnings.append({
                "level": "warning",
                "message": f"Long homopolymer ({max_homopolymer} bases)",
            })

        if short_sequences > total_sequences * 0.5:
            warnings.append({
                "level": "danger",
                "message": f"Many short sequences ({short_sequences}) - may indicate poor assembly",
            })
        elif short_sequences > total_sequences * 0.1:
            warnings.append({
                "level": "warning",
                "message": f"Some short sequences ({short_sequences})",
            })

        if long_sequences > 0:
            warnings.append({
                "level": "warning",
                "message": f"Very long sequences detected ({long_sequences}) - may indicate contamination",
            })

        duplicate_percent = (duplicate_sequences / total_sequences) * 100 if total_sequences > 0 else 0
        if duplicate_percent > 10:
            warnings.append({
                "level": "warning",
                "message": f"Duplicate sequences detected ({duplicate_sequences}, {duplicate_percent:.1f}%)",
            })

        if ecc_status.get("genome_size_status") == "Atypical":
            warnings.append({
                "level": "warning",
                "message": (
                    f"Atypical genome size ({ecc_status['genome_size_mbp']:.2f} Mbp) for the "
                    f"Enterobacter cloacae complex (expected: {ecc_status['expected_genome_size']})"
                ),
            })

        if ecc_status.get("assembly_quality") == "Fragmented":
            warnings.append({
                "level": "warning",
                "message": f"High contig count ({ecc_status['contig_count']}) - consider additional assembly polishing",
            })

        if species_result and "error" not in species_result:
            if not species_result.get("passed", False):
                warnings.append({
                    "level": "danger",
                    "message": (
                        f"Species mismatch: best match is {species_result.get('best_match', 'ND')} "
                        f"(ANI {species_result.get('ani_percent', 'ND')}%). Expected a member of the "
                        f"Enterobacter cloacae complex (ANI >= 95%). "
                        f"Sample will be EXCLUDED from downstream modules."
                    ),
                })
            if species_result.get("contamination_suspected", False):
                warnings.append({
                    "level": "danger",
                    "message": (
                        f"Contamination suspected: second best match is "
                        f"{species_result.get('second_best_match', 'unknown')} "
                        f"(ANI {species_result.get('second_best_ani', 'ND')}%), "
                        f"which is not an ECC member."
                    ),
                })

        return warnings

    def create_individual_html_report(self, results: Dict[str, Any], output_dir: str) -> str:
        """Write the per-sample HTML QC report and return its path."""
        report_name = results["filename"]
        if report_name.endswith(".gz"):
            report_name = report_name[:-3]
        filename_no_ext = Path(report_name).stem
        sample_dir = os.path.join(output_dir, filename_no_ext)
        os.makedirs(sample_dir, exist_ok=True)

        html_file = os.path.join(sample_dir, f"{filename_no_ext}_fasta_qc_report.html")

        sample = results["filename"]
        total_sequences = results["total_sequences"]
        total_length = results["total_length"]
        n50 = results["n50"]
        gc_percent = results["gc_percent"]
        at_percent = results["at_percent"]
        ambiguous_percent = results["ambiguous_percent"]
        ecc_status = results.get("ecc_status", {})
        species_check = results.get("species_check", {})
        species_status = results.get("species_status", "NA")

        warnings_html = ""
        for warning in results.get("warnings", []):
            if warning["level"] == "danger":
                color, bg = "#b91c1c", "#fef2f2"
            else:
                color, bg = "#b45309", "#fffbeb"
            warnings_html += f"""
                <div style="background: {bg}; padding: 10px; border-radius: 6px; margin: 5px 0; border-left: 4px solid {color};">
                    <div style="font-weight: bold; color: {color};">{warning['level'].upper()}</div>
                    <div>{warning['message']}</div>
                </div>
"""

        exclusion_banner_html = ""
        if species_status == "No":
            exclusion_banner_html = """
        <div class="report-section" style="border-left: 4px solid #b91c1c; background: #fef2f2;">
            <h2 style="color: #b91c1c; border-bottom: 2px solid #b91c1c;">Sample Excluded from Downstream Analysis</h2>
            <p style="color: #7f1d1d; font-weight: bold;">
                This sample failed the fastANI species confirmation (best match is not a member of the
                Enterobacter cloacae complex or ANI is below 95%). It will NOT be forwarded to the MLST,
                hsp60, AMR, ABRicate, or summary modules.
            </p>
        </div>
"""

        composition_html = f"""
                <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 15px; margin-top: 15px;">
                    <div class="metric-card"><div class="metric-value">{results['gc_percent']:.1f}%</div><div class="metric-label">GC Content</div></div>
                    <div class="metric-card"><div class="metric-value">{results['at_percent']:.1f}%</div><div class="metric-label">AT Content</div></div>
                    <div class="metric-card"><div class="metric-value">{results['a_percent']:.1f}%</div><div class="metric-label">Adenine (A)</div></div>
                    <div class="metric-card"><div class="metric-value">{results['t_percent']:.1f}%</div><div class="metric-label">Thymine (T)</div></div>
                    <div class="metric-card"><div class="metric-value">{results['g_percent']:.1f}%</div><div class="metric-label">Guanine (G)</div></div>
                    <div class="metric-card"><div class="metric-value">{results['c_percent']:.1f}%</div><div class="metric-label">Cytosine (C)</div></div>
                </div>
"""

        length_dist_html = ""
        for length_range, count in results["length_distribution"].items():
            percentage = (count / total_sequences * 100) if total_sequences > 0 else 0
            length_dist_html += f"""
                        <tr>
                            <td>{length_range}</td>
                            <td>{count:,}</td>
                            <td>{percentage:.1f}%</td>
                        </tr>
"""

        ecc_html = ""
        if ecc_status:
            genome_color = "#15803d" if ecc_status["genome_size_status"] == "Normal" else "#b45309"
            gc_color = "#15803d" if ecc_status["gc_status"] == "Normal" else "#b45309"
            if ecc_status["assembly_quality"] == "Good":
                assembly_color = "#15803d"
            elif ecc_status["assembly_quality"] == "Moderate":
                assembly_color = "#b45309"
            else:
                assembly_color = "#b91c1c"

            ecc_html = f"""
            <div class="report-section">
                <h2>Enterobacter cloacae Complex Analysis</h2>
                <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px;">
                    <div class="metric-card">
                        <div class="metric-label">Genome Size</div>
                        <div class="metric-value" style="color: {genome_color};">{ecc_status['genome_size_mbp']:.2f} Mbp</div>
                        <div class="metric-label">Status: {ecc_status['genome_size_status']}</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">GC Content</div>
                        <div class="metric-value" style="color: {gc_color};">{results['gc_percent']:.1f}%</div>
                        <div class="metric-label">Expected: {ecc_status['expected_gc_range']}</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">Assembly Quality</div>
                        <div class="metric-value" style="color: {assembly_color};">{ecc_status['assembly_quality']}</div>
                        <div class="metric-label">Contigs: {ecc_status['contig_count']}</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">Expected Size</div>
                        <div class="metric-value">{ecc_status['expected_genome_size']}</div>
                        <div class="metric-label">Typical ECC</div>
                    </div>
                </div>
            </div>
"""

        species_html = ""
        if species_check and "error" not in species_check:
            pass_color = "#15803d" if species_check.get("passed") else "#b91c1c"
            contam_color = "#b45309" if species_check.get("contamination_suspected") else "#15803d"
            all_matches = ""
            for sp, ani in species_check.get("all_matches", {}).items():
                all_matches += f"<li>{sp}: {ani}%</li>"
            second_ani = species_check.get("second_best_ani")
            second_ani_display = f"{second_ani}%" if second_ani is not None else "ND"
            species_html = f"""
            <div class="report-section">
                <h2>Species Confirmation (fastANI)</h2>
                <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px;">
                    <div class="metric-card">
                        <div class="metric-label">Best Match</div>
                        <div class="metric-value">{species_check.get('best_match', 'ND')}</div>
                        <div class="metric-label">ANI: {species_check.get('ani_percent', 'ND')}%</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">ECC Confirmed</div>
                        <div class="metric-value" style="color: {pass_color};">{'Yes' if species_check.get('passed') else 'No'}</div>
                        <div class="metric-label">Threshold >= 95%</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">Contamination Suspected</div>
                        <div class="metric-value" style="color: {contam_color};">{'Yes' if species_check.get('contamination_suspected') else 'No'}</div>
                        <div class="metric-label">Second best > 90% and not ECC</div>
                    </div>
                    <div class="metric-card">
                        <div class="metric-label">Second Best</div>
                        <div class="metric-value">{species_check.get('second_best_match', 'ND') or 'ND'}</div>
                        <div class="metric-label">ANI: {second_ani_display}</div>
                    </div>
                </div>
                <details style="margin-top: 15px;">
                    <summary style="cursor: pointer; font-weight: bold; color: #0f766e;">All ANI values</summary>
                    <ul>
                        {all_matches}
                    </ul>
                </details>
            </div>
"""
        elif species_status == "NA":
            species_html = """
            <div class="report-section">
                <h2>Species Confirmation (fastANI)</h2>
                <p style="color: #b45309; font-weight: bold;">
                    Species check could not be performed (fastANI not installed or ref_db/ empty).
                    Sample will be retained in downstream modules because species status is unknown.
                </p>
            </div>
"""

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - FASTA QC Report</title>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ background: #f8fafc; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; color: #18181b; padding: 20px; min-height: 100vh; }}
        .container {{ max-width: 1600px; margin: 0 auto; }}
        .header {{ background: #0f172a; color: #ffffff; padding: 25px; border-radius: 8px; border-bottom: 4px solid #0f766e; text-align: center; margin-bottom: 25px; }}
        .header h1 {{ font-size: 28px; letter-spacing: 3px; }}
        .header p {{ color: #d4d4d8; margin-top: 6px; font-size: 14px; }}
        .quote-container {{ background: rgba(255, 255, 255, 0.08); border: 1px solid rgba(255, 255, 255, 0.15); padding: 15px 20px; border-radius: 8px; margin-top: 15px; text-align: center; min-height: 70px; display: flex; flex-direction: column; justify-content: center; transition: opacity 0.5s ease-in-out; }}
        .quote-text {{ font-size: 15px; font-style: italic; color: #ffffff; margin-bottom: 6px; }}
        .quote-author {{ font-size: 12px; color: #5eead4; font-weight: bold; }}
        .report-section {{ background: #ffffff; color: #18181b; padding: 25px; border-radius: 8px; margin-bottom: 20px; border: 1px solid #e4e4e7; }}
        .report-section h2 {{ color: #0f172a; border-bottom: 2px solid #0f766e; padding-bottom: 8px; margin-bottom: 18px; font-size: 20px; }}
        .metrics-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 20px; margin-top: 15px; }}
        .metric-card {{ background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 18px; border-radius: 6px; }}
        .metric-label {{ font-size: 13px; color: #52525b; margin-bottom: 5px; }}
        .metric-value {{ font-size: 22px; font-weight: bold; }}
        .stat-table {{ width: 100%; border-collapse: collapse; margin: 20px 0; background: #ffffff; border: 1px solid #e4e4e7; }}
        .stat-table th {{ background: #0f172a; color: #ffffff; padding: 12px; text-align: left; font-weight: bold; }}
        .stat-table td {{ padding: 10px; border-bottom: 1px solid #e4e4e7; }}
        .stat-table tr:nth-child(even) {{ background-color: #fafafa; }}
        .stat-table tr:hover {{ background-color: #f4f4f5; }}
        .footer {{ text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }}
        .footer strong {{ color: #ffffff; }}
        @media (max-width: 768px) {{ .metrics-grid {{ grid-template-columns: 1fr; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>FASTA QC Report - Enterobacter cloacae complex</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        {exclusion_banner_html}

        <div class="report-section">
            <h2>Sample Information</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Sample Name</div><div class="metric-value">{sample}</div></div>
                <div class="metric-card"><div class="metric-label">Analysis Date</div><div class="metric-value">{results['analysis_date']}</div></div>
                <div class="metric-card"><div class="metric-label">File Size</div><div class="metric-value">{results['file_size_mb']:.2f} MB</div></div>
            </div>
        </div>

        <div class="report-section">
            <h2>FASTA QC Summary</h2>
            <div class="metrics-grid">
                <div class="metric-card"><div class="metric-label">Total Sequences</div><div class="metric-value">{total_sequences:,}</div></div>
                <div class="metric-card"><div class="metric-label">Total Length</div><div class="metric-value">{total_length:,}</div><div class="metric-label">base pairs</div></div>
                <div class="metric-card"><div class="metric-label">N50</div><div class="metric-value">{n50:,}</div><div class="metric-label">base pairs</div></div>
                <div class="metric-card"><div class="metric-label">GC Content</div><div class="metric-value">{gc_percent:.1f}%</div><div class="metric-label">ECC expected: 52-60%</div></div>
                <div class="metric-card"><div class="metric-label">AT Content</div><div class="metric-value">{at_percent:.1f}%</div></div>
                <div class="metric-card"><div class="metric-label">Ambiguous Bases</div><div class="metric-value">{ambiguous_percent:.2f}%</div></div>
            </div>
        </div>

        <div class="report-section">
            <h2>Basic Statistics</h2>
            <table class="stat-table">
                <thead><tr><th>Metric</th><th>Value</th><th>Description</th></tr></thead>
                <tbody>
                    <tr><td><strong>Total Sequences</strong></td><td>{results['total_sequences']:,}</td><td>Number of sequences in the file</td></tr>
                    <tr><td><strong>Total Length</strong></td><td>{results['total_length']:,} bp</td><td>Total number of bases</td></tr>
                    <tr><td><strong>Total Bases</strong></td><td>{results['total_bases']:,} bp</td><td>Total bases excluding ambiguous characters</td></tr>
                    <tr><td><strong>Longest Sequence</strong></td><td>{results['longest_sequence']:,} bp</td><td>Length of the longest sequence</td></tr>
                    <tr><td><strong>Shortest Sequence</strong></td><td>{results['shortest_sequence']:,} bp</td><td>Length of the shortest sequence</td></tr>
                    <tr><td><strong>Mean Length</strong></td><td>{results['mean_length']:,.0f} bp</td><td>Average sequence length</td></tr>
                    <tr><td><strong>Median Length</strong></td><td>{results['median_length']:,} bp</td><td>Median sequence length</td></tr>
                    <tr><td><strong>N50</strong></td><td>{results['n50']:,} bp</td><td>Length for which 50% of total bases are in longer sequences</td></tr>
                    <tr><td><strong>N75</strong></td><td>{results['n75']:,} bp</td><td>Length for which 75% of total bases are in longer sequences</td></tr>
                    <tr><td><strong>N90</strong></td><td>{results['n90']:,} bp</td><td>Length for which 90% of total bases are in longer sequences</td></tr>
                    <tr><td><strong>L50</strong></td><td>{results['l50']:,}</td><td>Number of sequences that make up 50% of total length</td></tr>
                    <tr><td><strong>L75</strong></td><td>{results['l75']:,}</td><td>Number of sequences that make up 75% of total length</td></tr>
                    <tr><td><strong>L90</strong></td><td>{results['l90']:,}</td><td>Number of sequences that make up 90% of total length</td></tr>
                </tbody>
            </table>
        </div>

        <div class="report-section">
            <h2>Nucleotide Composition</h2>
            {composition_html}
        </div>

        <div class="report-section">
            <h2>Length Distribution</h2>
            <table class="stat-table">
                <thead><tr><th>Length Range</th><th>Count</th><th>Percentage</th></tr></thead>
                <tbody>{length_dist_html}</tbody>
            </table>
        </div>

        {ecc_html}
        {species_html}

        <div class="report-section">
            <h2>Quality Warnings</h2>
            {warnings_html if warnings_html else '<p style="color: #15803d; font-weight: bold;">No quality warnings detected</p>'}
        </div>

        <div class="report-section">
            <h2>Additional Statistics</h2>
            <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px; margin-top: 15px;">
                <div class="metric-card"><div class="metric-value">{results['sequences_with_n']:,}</div><div class="metric-label">Sequences with Ns</div></div>
                <div class="metric-card"><div class="metric-value">{results['total_n_bases']:,}</div><div class="metric-label">Total N Bases</div></div>
                <div class="metric-card"><div class="metric-value">{results['max_n_run']:,}</div><div class="metric-label">Max N-run</div></div>
                <div class="metric-card"><div class="metric-value">{results['homopolymers_count']:,}</div><div class="metric-label">Homopolymers</div></div>
                <div class="metric-card"><div class="metric-value">{results['max_homopolymer']:,}</div><div class="metric-label">Max Homopolymer</div></div>
                <div class="metric-card"><div class="metric-value">{results['duplicate_sequences']:,}</div><div class="metric-label">Duplicate Sequences</div></div>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - FASTA QC Analysis Module</p>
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

        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)

        self.logger.info(f"HTML report generated: {html_file}")
        return html_file

    def create_summary_report(self, all_results: List[Dict[str, Any]], output_dir: str):
        """Write batch-level TSV, JSON, HTML summaries and the species filter files."""
        successful_results = [r for r in all_results if r.get("status") == "success"]
        if not successful_results:
            self.logger.warning("No successful analyses to create summary report")
            return

        tsv_file = os.path.join(output_dir, "FASTA_QC_summary.tsv")
        with open(tsv_file, "w", encoding="utf-8") as f:
            headers = [
                "Filename", "Total Sequences", "Total Length", "Total Bases",
                "GC Content (%)", "AT Content (%)", "N50", "N75", "N90",
                "Median Length", "Mean Length", "Longest Sequence", "Shortest Sequence",
                "Ambiguous Bases (%)", "Sequences with Ns", "Max N-run",
                "Homopolymers", "Max Homopolymer", "Duplicate Sequences",
                "Short Sequences (<100 bp)", "Long Sequences (>1M bp)",
                "File Size (MB)", "Warnings", "ECC Status",
                "Best Species", "ANI (%)", "ECC Confirmed", "Contamination Suspected",
            ]
            f.write("\t".join(headers) + "\n")

            for result in successful_results:
                ecc_status = result.get("ecc_status", {})
                status_str = f"GC:{ecc_status.get('gc_status', 'Unknown')},Size:{ecc_status.get('genome_size_status', 'Unknown')}"
                sc = result.get("species_check", {}) or {}
                best_species = sc.get("best_match", "ND")
                ani = sc.get("ani_percent", "ND")
                species_confirmed = result.get("species_status", self._species_status(sc))
                contam = "Yes" if sc.get("contamination_suspected") else "No"

                row = [
                    result["filename"],
                    str(result["total_sequences"]),
                    str(result["total_length"]),
                    str(result["total_bases"]),
                    f"{result['gc_percent']:.2f}",
                    f"{result['at_percent']:.2f}",
                    str(result["n50"]),
                    str(result["n75"]),
                    str(result["n90"]),
                    str(result["median_length"]),
                    f"{result['mean_length']:.0f}",
                    str(result["longest_sequence"]),
                    str(result["shortest_sequence"]),
                    f"{result['ambiguous_percent']:.2f}",
                    str(result["sequences_with_n"]),
                    str(result["max_n_run"]),
                    str(result["homopolymers_count"]),
                    str(result["max_homopolymer"]),
                    str(result["duplicate_sequences"]),
                    str(result["short_sequences"]),
                    str(result["long_sequences"]),
                    f"{result['file_size_mb']:.2f}",
                    str(len(result.get("warnings", []))),
                    status_str,
                    best_species,
                    str(ani),
                    species_confirmed,
                    contam,
                ]
                f.write("\t".join(row) + "\n")

        json_summary = self._create_json_summary(successful_results)
        json_file = os.path.join(output_dir, "FASTA_QC_summary.json")
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(json_summary, f, indent=2, default=str)

        display_results = [
            r for r in successful_results
            if r.get("species_status", self._species_status(r.get("species_check"))) != "No"
        ]
        excluded_count = len(successful_results) - len(display_results)

        if display_results:
            html_file = os.path.join(output_dir, "FASTA_QC_summary.html")
            self._create_summary_html_report(display_results, html_file, json_summary, excluded_count)
            self.logger.info(f"HTML summary created: {html_file}")
        else:
            self.logger.warning(
                "All samples failed the fastANI species check - summary HTML not generated. "
                "See FASTA_QC_species_excluded.txt."
            )

        self._write_species_filter_files(successful_results, output_dir)

        self.logger.info(f"TSV summary created: {tsv_file}")
        self.logger.info(f"JSON summary created: {json_file}")

    def _write_species_filter_files(self, successful_results: List[Dict[str, Any]], output_dir: str):
        """Write species-passed and species-excluded lists for the orchestrator.

        - 'Yes' -> forward
        - 'NA'  -> forward (check unavailable; cannot prove non-ECC status)
        - 'No'  -> exclude (explicitly failed the fastANI species check)
        """
        passed_file = os.path.join(output_dir, "FASTA_QC_species_passed.txt")
        excluded_file = os.path.join(output_dir, "FASTA_QC_species_excluded.txt")

        passed = []
        excluded = []
        for r in successful_results:
            status = r.get("species_status", self._species_status(r.get("species_check")))
            if status == "No":
                excluded.append(r["filename"])
            else:
                passed.append(r["filename"])

        with open(passed_file, "w", encoding="utf-8") as f:
            for name in passed:
                f.write(name + "\n")

        with open(excluded_file, "w", encoding="utf-8") as f:
            for name in excluded:
                f.write(name + "\n")

        self.logger.info(
            f"Species filter: {len(passed)} passed, {len(excluded)} excluded -> {passed_file}"
        )
        if excluded:
            self.logger.warning(f"Samples excluded from downstream modules: {', '.join(excluded)}")

    def _create_json_summary(self, successful_results: List[Dict[str, Any]]) -> Dict[str, Any]:
        """Build the batch-level JSON summary, including species filter lists."""
        passed_names = [
            r["filename"] for r in successful_results
            if r.get("species_status", self._species_status(r.get("species_check"))) in ("Yes", "NA")
        ]
        excluded_names = [
            r["filename"] for r in successful_results
            if r.get("species_status", self._species_status(r.get("species_check"))) == "No"
        ]

        return {
            "metadata": {
                "tool": self.metadata["tool_name"],
                "version": self.metadata["version"],
                "biopython_version": self.metadata["biopython_version"],
                "analysis_date": self.metadata["analysis_date"],
                "total_files": len(successful_results),
                "total_sequences": sum(r["total_sequences"] for r in successful_results),
                "total_length": sum(r["total_length"] for r in successful_results),
            },
            "statistics": {
                "gc_content_range": {
                    "min": min(r["gc_percent"] for r in successful_results) if successful_results else 0,
                    "max": max(r["gc_percent"] for r in successful_results) if successful_results else 0,
                    "mean": statistics.mean(r["gc_percent"] for r in successful_results) if successful_results else 0,
                    "median": statistics.median(r["gc_percent"] for r in successful_results) if successful_results else 0,
                },
                "n50_range": {
                    "min": min(r["n50"] for r in successful_results) if successful_results else 0,
                    "max": max(r["n50"] for r in successful_results) if successful_results else 0,
                    "mean": statistics.mean(r["n50"] for r in successful_results) if successful_results else 0,
                    "median": statistics.median(r["n50"] for r in successful_results) if successful_results else 0,
                },
                "files_with_warnings": sum(1 for r in successful_results if r.get("warnings")),
                "total_warnings": sum(len(r.get("warnings", [])) for r in successful_results),
                "files_with_high_gc": sum(1 for r in successful_results if r["gc_percent"] > self.thresholds["gc_normal"][1]),
                "files_with_low_gc": sum(1 for r in successful_results if r["gc_percent"] < self.thresholds["gc_normal"][0]),
                "files_confirmed_ecc": sum(1 for r in successful_results if r.get("species_status") == "Yes"),
                "files_species_check_na": sum(1 for r in successful_results if r.get("species_status") == "NA"),
                "files_failed_species_check": sum(1 for r in successful_results if r.get("species_status") == "No"),
                "files_with_contamination_suspected": sum(
                    1 for r in successful_results
                    if (r.get("species_check") or {}).get("contamination_suspected", False)
                ),
            },
            "species_filter": {
                "passed_files": passed_names,
                "excluded_files": excluded_names,
                "policy": "Yes -> forward, NA -> forward (check unavailable), No -> exclude",
            },
            "files": successful_results,
        }

    def _create_summary_html_report(self, successful_results: List[Dict[str, Any]],
                                    html_file: str, json_summary: Dict[str, Any],
                                    excluded_count: int = 0):
        """Write the batch-level HTML summary for samples not explicitly excluded."""
        table_rows = ""
        for result in successful_results:
            warning_count = len(result.get("warnings", []))
            warning_class = "none" if warning_count == 0 else "low" if warning_count < 3 else "high"
            sc = result.get("species_check", {}) or {}
            best_species = sc.get("best_match", "ND")
            ani = sc.get("ani_percent", "ND")
            status = result.get("species_status", self._species_status(sc))
            confirmed = "Yes" if status == "Yes" else "NA"
            contam_flag = " (contamination suspected)" if sc.get("contamination_suspected") else ""
            species_display = f"{best_species} - ECC confirmed: {confirmed}{contam_flag}"
            ani_display = f"{ani}%" if ani != "ND" else "ND"

            if warning_class == "none":
                badge_bg, badge_color = "#f4f4f5", "#3f3f46"
            elif warning_class == "low":
                badge_bg, badge_color = "#fef3c7", "#b45309"
            else:
                badge_bg, badge_color = "#fee2e2", "#b91c1c"

            table_rows += f"""
                        <tr>
                            <td><strong>{result['filename']}</strong></td>
                            <td>{result['total_sequences']:,}</td>
                            <td>{result['total_length']:,}</td>
                            <td>{result['total_bases']:,}</td>
                            <td>{result['gc_percent']:.1f}</td>
                            <td>{result['at_percent']:.1f}</td>
                            <td>{result['n50']:,}</td>
                            <td>{result['n75']:,}</td>
                            <td>{result['n90']:,}</td>
                            <td>{result['median_length']:,}</td>
                            <td>{result['mean_length']:.0f}</td>
                            <td>{result['longest_sequence']:,}</td>
                            <td>{result['shortest_sequence']:,}</td>
                            <td>{result['ambiguous_percent']:.2f}</td>
                            <td>{result['sequences_with_n']:,}</td>
                            <td>{result['max_n_run']:,}</td>
                            <td>{result['homopolymers_count']:,}</td>
                            <td>{result['max_homopolymer']:,}</td>
                            <td>{result['duplicate_sequences']:,}</td>
                            <td>{result['short_sequences']:,}</td>
                            <td>{result['long_sequences']:,}</td>
                            <td>{result['file_size_mb']:.2f}</td>
                            <td><span style="display: inline-block; padding: 2px 8px; border-radius: 12px; font-size: 11px; font-weight: bold; background: {badge_bg}; color: {badge_color};">{warning_count}</span></td>
                            <td>{ani_display}</td>
                            <td>{species_display}</td>
                        </tr>
"""

        total_sequences = sum(r["total_sequences"] for r in successful_results)
        total_length = sum(r["total_length"] for r in successful_results)
        total_warnings = sum(len(r.get("warnings", [])) for r in successful_results)

        excluded_note_html = ""
        if excluded_count > 0:
            excluded_note_html = f"""
        <div class="report-section" style="border-left: 4px solid #a1a1aa; background: #fafafa;">
            <p style="color: #52525b; font-size: 13px; margin: 0;">
                <strong>Note:</strong> {excluded_count} additional sample(s) failed the fastANI
                species check and are not shown here. See
                <code>FASTA_QC_species_excluded.txt</code> for the list.
            </p>
        </div>
"""

        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE - FASTA QC Summary Report</title>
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
        .summary-table {{ width: 100%; border-collapse: collapse; margin-top: 20px; font-size: 12px; }}
        .summary-table th {{ background: #0f172a; color: #ffffff; padding: 12px; text-align: left; font-weight: bold; }}
        .summary-table td {{ padding: 10px; border-bottom: 1px solid #e4e4e7; }}
        .summary-table tr:nth-child(even) {{ background-color: #fafafa; }}
        .summary-table tr:hover {{ background-color: #f4f4f5; }}
        .stats-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 15px; margin-bottom: 20px; }}
        .stat-card {{ background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 15px; border-radius: 6px; text-align: center; }}
        .stat-value {{ font-size: 24px; font-weight: bold; margin-bottom: 5px; }}
        .stat-label {{ font-size: 12px; color: #52525b; }}
        .footer {{ text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }}
        .footer strong {{ color: #ffffff; }}
        .table-container {{ overflow-x: auto; margin: 20px 0; max-height: 600px; overflow-y: auto; }}
        @media (max-width: 768px) {{ .summary-table {{ font-size: 11px; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>FASTA QC Summary Report - Enterobacter cloacae complex</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>

        <div class="report-section">
            <h2>FASTA QC Summary - All Samples</h2>

            <div class="stats-grid">
                <div class="stat-card"><div class="stat-value">{len(successful_results)}</div><div class="stat-label">SAMPLES PROCESSED</div></div>
                <div class="stat-card"><div class="stat-value">{total_sequences:,}</div><div class="stat-label">TOTAL SEQUENCES</div></div>
                <div class="stat-card"><div class="stat-value">{total_length:,}</div><div class="stat-label">TOTAL BASES</div></div>
                <div class="stat-card"><div class="stat-value">{total_warnings}</div><div class="stat-label">TOTAL WARNINGS</div></div>
            </div>

            <h3>Enterobacter cloacae complex Analysis Statistics</h3>
            <p><strong>Analysis Date:</strong> {self.metadata['analysis_date']}</p>
            <p><strong>Tool Version:</strong> {self.metadata['version']}</p>
            <p><strong>Biopython Version:</strong> {self.metadata['biopython_version']}</p>
        </div>

        {excluded_note_html}

        <div class="report-section">
            <h2>Detailed FASTA QC Results + Species Check</h2>
            <p style="color: #52525b; margin-bottom: 15px;">
                Species column shows the best fastANI match and ECC confirmation
                (Yes / NA when the check was unavailable). Samples that explicitly
                failed the species check are not listed here.
            </p>

            <div class="table-container">
                <table class="summary-table" id="qc-summary-table">
                    <thead>
                        <tr>
                            <th>Filename</th><th>Total Sequences</th><th>Total Length</th><th>Total Bases</th>
                            <th>GC Content (%)</th><th>AT Content (%)</th><th>N50</th><th>N75</th><th>N90</th>
                            <th>Median Length</th><th>Mean Length</th><th>Longest Sequence</th><th>Shortest Sequence</th>
                            <th>Ambiguous Bases (%)</th><th>Sequences with Ns</th><th>Max N-run</th>
                            <th>Homopolymers</th><th>Max Homopolymer</th><th>Duplicate Sequences</th>
                            <th>Short Sequences (&lt;100 bp)</th><th>Long Sequences (&gt;1M bp)</th>
                            <th>File Size (MB)</th><th>Warnings</th>
                            <th>ANI (%)</th><th>Species</th>
                        </tr>
                    </thead>
                    <tbody>
                        {table_rows}
                    </tbody>
                </table>
            </div>
        </div>

        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - FASTA QC Summary Report (with fastANI species confirmation)</p>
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

        with open(html_file, "w", encoding="utf-8") as f:
            f.write(html_content)

    def process_files(self, pattern: str, output_dir: str = "fasta_qc_results") -> List[Dict[str, Any]]:
        """Run QC on all FASTA files matching pattern and write all reports."""
        print("\n" + "=" * 80)
        print("ENTEROSCOPE FASTA QC - Enterobacter cloacae complex Quality Control")
        print("=" * 80)
        print(f"Author: Brown Beckley | Email: {self.metadata['email']}")
        print(f"Affiliation: {self.metadata['affiliation']}")
        print("=" * 80)
        print(f"Output directory: {output_dir}")
        print(f"Using {self.cpus} CPU cores")
        if self.species_refs:
            print(f"Species references: {', '.join(self.species_refs.keys())}")
        else:
            print("Species check disabled (no references found in ref_db/)")
        print("=" * 80)

        fasta_extensions = [".fna", ".fasta", ".fa", ".faa", ".fn", ".fna.gz", ".fasta.gz", ".fa.gz"]
        files = []
        files.extend(glob.glob(pattern))
        if not files:
            for ext in fasta_extensions:
                files.extend(glob.glob(f"{pattern}{ext}"))
        files.extend(glob.glob(f"{pattern}.gz"))
        files = list(set([f for f in files if os.path.exists(f)]))

        if not files:
            self.logger.error(f"No FASTA files found matching pattern: {pattern}")
            self.logger.info(f"Supported extensions: {', '.join(fasta_extensions)}")
            return []

        self.logger.info(f"Found {len(files)} FASTA files: {[Path(f).name for f in files]}")
        os.makedirs(output_dir, exist_ok=True)

        all_results = []
        successful_files = 0

        with ThreadPoolExecutor(max_workers=self.cpus) as executor:
            future_to_file = {executor.submit(self.analyze_file, f): f for f in files}
            for future in as_completed(future_to_file):
                file = future_to_file[future]
                try:
                    result = future.result()
                    all_results.append(result)
                    if result.get("status") == "success":
                        successful_files += 1
                        if result.get("species_status") != "No":
                            self.create_individual_html_report(result, output_dir)
                        else:
                            sc = result.get("species_check") or {}
                            self.logger.warning(
                                f"{result['filename']}: excluded from HTML "
                                f"(best match: {sc.get('best_match', 'ND')}, "
                                f"ANI {sc.get('ani_percent', 'ND')}%)"
                            )
                    else:
                        self.logger.error(f"{result['filename']}: {result.get('error', 'Unknown error')}")
                except Exception as e:
                    self.logger.error(f"{os.path.basename(file)}: ERROR - {str(e)}")
                    all_results.append({
                        "filename": os.path.basename(file),
                        "status": "error",
                        "error": str(e),
                    })

        if successful_files > 0:
            self.create_summary_report(all_results, output_dir)

        print("\n" + "=" * 80)
        print("ANALYSIS COMPLETE")
        print("=" * 80)
        print(f"Total files: {len(files)}")
        print(f"Successful analyses: {successful_files}")
        print(f"Failed analyses: {len(files) - successful_files}")

        successful_results = [r for r in all_results if r.get("status") == "success"]
        excluded = [r["filename"] for r in successful_results if r.get("species_status") == "No"]
        kept = len(successful_results) - len(excluded)
        print(f"Species check passed/unknown: {kept}")
        print(f"Species check failed (excluded): {len(excluded)}")
        if excluded:
            print(f"   Excluded samples: {', '.join(excluded)}")

        print("\nOUTPUT FILES:")
        print(f"   Per-sample HTML: {output_dir}/*/*_fasta_qc_report.html (passed/unknown only)")
        if successful_files > 1:
            print(f"   Summary TSV: {output_dir}/FASTA_QC_summary.tsv")
            print(f"   Summary JSON: {output_dir}/FASTA_QC_summary.json")
            if kept > 0:
                print(f"   Summary HTML: {output_dir}/FASTA_QC_summary.html (passed/unknown only)")
        print(f"   Species passed: {output_dir}/FASTA_QC_species_passed.txt")
        print(f"   Species excluded: {output_dir}/FASTA_QC_species_excluded.txt")
        print("=" * 80)
        return all_results


def main():
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Enteroscope FASTA QC - Enterobacter cloacae complex quality control with HTML reports and fastANI species confirmation",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run on all FASTA files (uses ./ref_db next to this script by default)
  python fasta_qc.py "*.fna"

  # Run on specific pattern
  python fasta_qc.py "genomes/*.fasta"

  # Run with custom output directory
  python fasta_qc.py "*.fa" --output my_qc_results

  # Run with a custom reference directory
  python fasta_qc.py "*.fna" --ref_dir /path/to/ref_db

Supported FASTA extensions: .fasta, .fa, .fna, .faa, .fn
Plain and gzip-compressed inputs are accepted (.gz is decompressed automatically),
for both query files and reference genomes in ref_db/.
Species check uses fastANI against all *.fna and *.fna.gz files in ref_db/.
For ECC confirmation, ensure enterobacter_*.fna references are present.

Per-sample output (1 file each):
  <sample>/<sample>_fasta_qc_report.html  (passed/unknown only)

Batch-level outputs:
  FASTA_QC_summary.tsv               (ECC Confirmed = Yes / No / NA - full audit)
  FASTA_QC_summary.json              (full audit)
  FASTA_QC_summary.html              (passed/unknown only + count-only exclusion note)
  FASTA_QC_species_passed.txt        (forward to next modules)
  FASTA_QC_species_excluded.txt      (drop)
        """,
    )
    parser.add_argument("pattern", help="File pattern for FASTA files (e.g., '*.fasta', 'genomes/*.fna')")
    parser.add_argument("--output", "-o", default="fasta_qc_results", help="Output directory (default: fasta_qc_results)")
    parser.add_argument("--cpus", "-c", type=int, default=None, help="Number of CPU cores to use (default: all available)")
    parser.add_argument("--ref_dir", default=None, help="Directory containing reference genomes (default: ./ref_db next to this script)")

    args = parser.parse_args()

    try:
        qc = EnteroscopeFASTAQC(cpus=args.cpus, ref_dir=args.ref_dir)
        qc.process_files(args.pattern, args.output)
    except Exception as e:
        print(f"FASTA QC analysis failed: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
