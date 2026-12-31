#!/usr/bin/env python3
"""
Enteroscope MGEFinder Module - mobile genetic element detection for
Enterobacter cloacae complex genomes.

Uses Prodigal for ORF prediction and DIAMOND against mobileOG-db, then joins
hits to mobileOG metadata for functional-category and source-class summaries.
Plain and gzip-compressed FASTA inputs are supported.

Per-sample output:
  <sample>/<sample>_mge.html

Batch-level outputs:
  <prefix>_summary.tsv
  <prefix>_all_hits.tsv
  <prefix>_summary.json
  <prefix>_summary.html

Database layout:
  - One or more .dmnd files in the database directory
  - A mobileOG metadata CSV with a mobileOG Entry Name column

Acknowledgements:
  - mobileOG-db team for the curated database
  - Doug Hyatt for Prodigal
  - Benjamin Buchfink for DIAMOND
  - James I. Mullet and Connor L. Brown for the mobileOG-pl parsing scripts

Author: Brown Beckley <brownbeckley94@gmail.com>
Affiliation: University of Ghana Medical School - Department of Medical Biochemistry
Version: 1.2.0
"""

import argparse
import atexit
import csv
import glob
import gzip
import html
import io
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

try:
    import psutil
except ImportError:
    psutil = None

NOT_ASSIGNED = "Not Assigned"

CATEGORY_ORDER = [
    "integration/excision",
    "transfer",
    "stability/transfer/defense",
    "phage",
    "replication/recombination/repair",
]

CATEGORY_LABELS = {
    "integration/excision": "Integration / Excision",
    "transfer": "Transfer (Conjugation / Competence)",
    "stability/transfer/defense": "Stability / Defense",
    "phage": "Phage",
    "replication/recombination/repair": "Replication / Repair",
    "other": "Other / Unclassified",
}

SOURCE_CLASS_ORDER = [
    "Insertion sequences",
    "Integrative elements",
    "Plasmids",
    "Bacteriophages",
    "Multiple",
]

SOURCE_COLUMN_MAP = {
    "ISFinder": "Insertion sequences",
    "AICE": "Integrative elements",
    "ICE": "Integrative elements",
    "CIME": "Integrative elements",
    "IME": "Integrative elements",
    "immedb": "Integrative elements",
    "COMPASS": "Plasmids",
    "PlasmidRefSeq": "Plasmids",
    "ACLAME": "Multiple",
    "pVOG": "Bacteriophages",
    "GPD": "Bacteriophages",
}

KEY_GENES = {
    "intI",
    "integrase",
    "xerC",
    "xerD",
    "tnp",
    "transposase",
    "resolvase",
    "traG",
    "traR",
    "traP",
    "virB",
    "virD",
    "virE",
    "mobA",
    "relaxase",
    "primase",
    "ardA",
    "mazE",
    "mazF",
    "yefM",
    "yoeB",
}

ECC_MARKERS = {
    "blaEC",
    "blaACT",
    "blaMIR",
    "blaDHA",
}

REPORT_CSS = """
        * { margin: 0; padding: 0; box-sizing: border-box; }
        body { background: #f8fafc; font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; color: #18181b; padding: 20px; min-height: 100vh; }
        .container { max-width: 1500px; margin: 0 auto; }
        .header { background: #0f172a; color: #ffffff; padding: 25px; border-radius: 8px; border-bottom: 4px solid #0f766e; text-align: center; margin-bottom: 25px; }
        .header h1 { font-size: 28px; letter-spacing: 3px; }
        .header p { color: #d4d4d8; margin-top: 6px; font-size: 14px; }
        .quote-container { background: rgba(255, 255, 255, 0.08); border: 1px solid rgba(255, 255, 255, 0.15); padding: 15px 20px; border-radius: 8px; margin-top: 15px; text-align: center; min-height: 70px; display: flex; flex-direction: column; justify-content: center; transition: opacity 0.5s ease-in-out; }
        .quote-text { font-size: 15px; font-style: italic; color: #ffffff; margin-bottom: 6px; }
        .quote-author { font-size: 12px; color: #5eead4; font-weight: bold; }
        .report-section { background: #ffffff; color: #18181b; padding: 25px; border-radius: 8px; margin-bottom: 20px; border: 1px solid #e4e4e7; }
        .report-section h2 { color: #0f172a; border-bottom: 2px solid #0f766e; padding-bottom: 8px; margin-bottom: 18px; font-size: 20px; }
        .report-section h3 { color: #0f172a; margin: 20px 0 10px 0; font-size: 16px; }
        .metrics-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 20px; margin-top: 15px; }
        .metric-card { background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 18px; border-radius: 6px; text-align: center; }
        .metric-label { font-size: 12px; color: #52525b; margin-bottom: 5px; text-transform: uppercase; letter-spacing: 0.5px; }
        .metric-value { font-size: 24px; font-weight: bold; }
        .stats-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 15px; margin-bottom: 20px; }
        .stat-card { background: #ffffff; color: #18181b; border: 1px solid #e4e4e7; border-top: 3px solid #0f766e; padding: 15px; border-radius: 6px; text-align: center; }
        .stat-value { font-size: 24px; font-weight: bold; margin-bottom: 5px; }
        .stat-label { font-size: 12px; color: #52525b; }
        .summary-table, .detailed-table, .results-table { width: 100%; border-collapse: collapse; margin-top: 20px; font-size: 13px; }
        .summary-table th, .detailed-table th, .results-table th { background: #0f172a; color: #ffffff; padding: 11px; text-align: left; font-weight: bold; }
        .summary-table td, .detailed-table td, .results-table td { padding: 10px; border-bottom: 1px solid #e4e4e7; vertical-align: top; }
        .summary-table tr:nth-child(even), .detailed-table tr:nth-child(even), .results-table tr:nth-child(even) { background-color: #fafafa; }
        .summary-table tr:hover, .detailed-table tr:hover, .results-table tr:hover { background-color: #f1f5f9; }
        .table-responsive { width: 100%; overflow-x: auto; margin: 20px 0; }
        .status-badge { display: inline-block; padding: 7px 13px; border-radius: 14px; font-weight: bold; font-size: 13px; margin: 10px 0; }
        .status-detected { background: #d1fae5; color: #15803d; }
        .status-none { background: #e4e4e7; color: #52525b; }
        .status-failed { background: #fee2e2; color: #b91c1c; }
        .status-warning { background: #fef3c7; color: #b45309; }
        .highlight-high { background-color: #d1fae5 !important; }
        .highlight-medium { background-color: #fef3c7 !important; }
        .top-hit { font-weight: bold; }
        .element-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(150px, 1fr)); gap: 10px; margin-top: 10px; }
        .element-card { background: #f0fdfa; color: #0f766e; border: 1px solid #99f6e4; padding: 10px; border-radius: 6px; text-align: center; font-weight: bold; font-size: 12px; word-break: break-word; }
        .warning-box { background: #fffbeb; border-left: 4px solid #b45309; padding: 15px; margin: 15px 0; border-radius: 6px; color: #92400e; }
        .interpretation-box { background: #f0fdfa; border-left: 4px solid #0f766e; padding: 15px; margin: 15px 0; border-radius: 6px; color: #0f172a; font-size: 0.95em; line-height: 1.6; }
        .note { font-size: 13px; color: #52525b; margin-top: 15px; line-height: 1.5; }
        .footer { text-align: center; margin-top: 30px; padding: 20px; background: #0f172a; color: #d4d4d8; border-radius: 8px; border-bottom: 4px solid #0f766e; font-size: 13px; }
        .footer strong { color: #ffffff; }
        .footer a { color: #5eead4; text-decoration: none; font-weight: bold; }
        @media (max-width: 768px) { .metrics-grid { grid-template-columns: 1fr; } .summary-table, .detailed-table, .results-table { font-size: 11px; } }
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
            quoteAuthor.textContent = '- ' + quote.author;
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


def _escape(value: Any) -> str:
    """Escape a value for safe inclusion in HTML."""
    return html.escape(str(value if value is not None else ""), quote=True)


def _normalize_gene(value: str) -> str:
    """Normalize a gene name for marker matching."""
    return re.sub(r"[^a-z0-9]", "", str(value or "").lower())


def _matches_gene(gene_name: str, markers: Set[str]) -> bool:
    """Return whether a gene name matches a marker or its allele variant."""
    normalized = _normalize_gene(gene_name)
    if not normalized:
        return False
    for marker in markers:
        key = _normalize_gene(marker)
        if normalized == key or normalized.startswith(key):
            return True
    return False


def _canonical_category(value: Any) -> str:
    """Map mobileOG category spellings to the report category keys."""
    raw = str(value or "other").strip() or "other"
    normalized = re.sub(r"[^a-z0-9]", "", raw.lower())
    aliases = {
        "integrationexcision": "integration/excision",
        "transfer": "transfer",
        "transferconjugationcompetence": "transfer",
        "stabilitytransferdefense": "stability/transfer/defense",
        "stabilitydefense": "stability/transfer/defense",
        "phage": "phage",
        "bacteriophage": "phage",
        "replicationrecombinationrepair": "replication/recombination/repair",
        "replicationrepair": "replication/recombination/repair",
        "other": "other",
    }
    return aliases.get(normalized, "other")


def sample_name_for_path(path: Path) -> str:
    """Return a sample name without FASTA or gzip extensions."""
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    return Path(name).stem


def _report_header(subtitle: str) -> str:
    """Return the shared Enteroscope report header."""
    return f"""
        <div class="header">
            <h1>ENTEROSCOPE</h1>
            <p>{_escape(subtitle)}</p>
            <div class="quote-container" id="quoteContainer">
                <div class="quote-text" id="quoteText"></div>
                <div class="quote-author" id="quoteAuthor"></div>
            </div>
        </div>
"""


def _report_footer() -> str:
    """Return the shared Enteroscope report footer."""
    return f"""
        <div class="footer">
            <p><strong>ENTEROSCOPE</strong> - Mobile Genetic Element Detection</p>
            <p>Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>
            <p>Author: Brown Beckley | University of Ghana Medical School - Department of Medical Biochemistry</p>
            <p>GitHub: <a href="https://github.com/bbeckley-hub">bbeckley-hub</a></p>
            <p>mobileOG-db, Prodigal, and DIAMOND</p>
        </div>
"""


@dataclass
class BlastHit:
    """A DIAMOND alignment joined to mobileOG metadata and ORF context."""

    qseqid: str
    qtitle: str
    sseqid: str
    mobileog_id: str
    pident: float
    length: int
    qlen: int
    evalue: float = 0.0
    bitscore: float = 0.0
    orf_start: Optional[int] = None
    orf_stop: Optional[int] = None
    strand: str = ""
    partial: str = ""
    start_codon: str = ""
    rbs_motif: str = ""
    rbs_spacer: str = ""
    gc_content: Optional[float] = None
    gene_name: str = ""
    annotation: str = ""
    major_category: str = "other"
    minor_category: str = ""
    database: str = ""
    evidence: str = ""
    taxonomy: str = ""
    source_databases: List[str] = field(default_factory=list)
    source_classes: List[str] = field(default_factory=list)

    @property
    def coverage(self) -> float:
        """Return percent of the query protein covered by the alignment."""
        if self.qlen <= 0:
            return 0.0
        return (self.length / self.qlen) * 100.0

    @property
    def specific_contig(self) -> str:
        """Return the contig identifier inferred from a Prodigal ORF name."""
        if "_" in self.qseqid:
            return "_".join(self.qseqid.split("_")[:-1])
        return self.qseqid


@dataclass
class SampleResult:
    """All MGE detection results and supporting evidence for one sample."""

    sample: str
    input_file: str
    total_hits: int = 0
    category_hits: Dict[str, List[BlastHit]] = field(default_factory=dict)
    key_gene_hits: List[BlastHit] = field(default_factory=list)
    ecc_marker_hits: List[BlastHit] = field(default_factory=list)
    raw_hits: List[BlastHit] = field(default_factory=list)
    contig_purity: List[Dict[str, Any]] = field(default_factory=list)
    evidence: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    status: str = "success"

    @property
    def category_counts(self) -> Dict[str, int]:
        """Return ORF-level hit counts per functional category."""
        return {category: len(hits) for category, hits in self.category_hits.items()}

    @property
    def source_class_counts(self) -> Dict[str, int]:
        """Return multi-label hit counts per source-database class."""
        counts = {source_class: 0 for source_class in SOURCE_CLASS_ORDER}
        for hit in self.raw_hits:
            for source_class in hit.source_classes or ["Multiple"]:
                if source_class in counts:
                    counts[source_class] += 1
        return counts

    @property
    def elements_summary(self) -> str:
        """Return a semicolon-joined list of detected mobileOG gene names."""
        names: Set[str] = set()
        for hits in self.category_hits.values():
            for hit in hits:
                if hit.gene_name and hit.gene_name != "NA":
                    names.add(hit.gene_name)
        return ";".join(sorted(names)) if names else NOT_ASSIGNED


class EnteroscopeMGETyper:
    """Detect mobile genetic elements with Prodigal and DIAMOND."""

    def __init__(
        self,
        database_dir: Path,
        min_id: float = 80.0,
        min_cov: float = 60.0,
        max_evalue: float = 1e-20,
        cpus: Optional[int] = None,
    ):
        """Initialize resource detection and mobileOG database loading."""
        self.logger = logging.getLogger(__name__)
        self.database_dir = Path(database_dir)
        self.min_id = min_id
        self.min_cov = min_cov
        self.max_evalue = max_evalue
        self.available_ram = self._get_available_ram()
        self.cpus = self._calculate_optimal_cpus(cpus)
        self.dmnd = self._locate_dmnd()
        self.metadata_csv = self._locate_metadata()
        self.metadata = self._load_metadata()
        self._temp_dirs: Set[str] = set()
        self._temp_lock = threading.Lock()
        atexit.register(self._cleanup_temp_dirs)

    def _make_temp_dir(self) -> Path:
        """Create a tracked temporary directory for one sample."""
        path = tempfile.mkdtemp(prefix="mge_")
        with self._temp_lock:
            self._temp_dirs.add(path)
        return Path(path)

    def _release_temp_dir(self, path: Path) -> None:
        """Remove a sample temporary directory and forget its path."""
        with self._temp_lock:
            self._temp_dirs.discard(str(path))
        shutil.rmtree(path, ignore_errors=True)

    def _cleanup_temp_dirs(self) -> None:
        """Remove any temporary directories left by an interrupted run."""
        with self._temp_lock:
            paths = list(self._temp_dirs)
            self._temp_dirs.clear()
        for path in paths:
            shutil.rmtree(path, ignore_errors=True)

    @staticmethod
    def _get_available_ram() -> float:
        """Return available RAM in gigabytes."""
        if psutil is None:
            return 8.0
        try:
            return psutil.virtual_memory().available / (1024 ** 3)
        except Exception:
            return 8.0

    @staticmethod
    def _calculate_optimal_cpus(user_cpus: Optional[int] = None) -> int:
        """Return a bounded CPU count using tiered automatic scaling."""
        if user_cpus is not None:
            return max(1, user_cpus)
        if psutil is None:
            return max(1, min(os.cpu_count() or 2, 32))
        try:
            total = psutil.cpu_count(logical=False) or os.cpu_count() or 2
            if total <= 4:
                optimal = total
            elif total <= 8:
                optimal = total - 1
            elif total <= 16:
                optimal = max(8, total - 1)
            elif total <= 32:
                optimal = max(16, total - 3)
            else:
                optimal = min(32, int(total * 0.95))
            return max(1, min(optimal, total))
        except Exception:
            return max(1, min(os.cpu_count() or 4, 32))

    def _locate_dmnd(self) -> Path:
        """Return the mobileOG DIAMOND database file."""
        matches = sorted(self.database_dir.glob("*.dmnd"))
        if not matches:
            raise FileNotFoundError(f"Missing database: no .dmnd file in {self.database_dir}")
        return matches[0]

    def _locate_metadata(self) -> Path:
        """Return the mobileOG metadata CSV file."""
        matches = sorted(self.database_dir.glob("*metadata*.csv"))
        if not matches:
            matches = sorted(self.database_dir.glob("mobileOG-db-*.csv"))
        if not matches:
            matches = sorted(self.database_dir.glob("*All.csv"))
        if not matches:
            raise FileNotFoundError(f"Missing metadata: no metadata CSV in {self.database_dir}")
        return matches[0]

    @staticmethod
    def _positive_value(value: Any) -> bool:
        """Interpret a metadata source indicator as positive when numeric or boolean."""
        if value is None:
            return False
        text = str(value).strip()
        if not text:
            return False
        if text.lower() in {"true", "yes", "y"}:
            return True
        try:
            return float(text) > 0
        except (ValueError, TypeError):
            return False

    def _load_metadata(self) -> Dict[str, Dict[str, Any]]:
        """Load mobileOG metadata into a dictionary keyed by mobileOG ID."""
        index: Dict[str, Dict[str, Any]] = {}
        try:
            with open(self.metadata_csv, "r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                if not reader.fieldnames:
                    return index
                available_cols = set(reader.fieldnames)
                source_cols = [column for column in SOURCE_COLUMN_MAP if column in available_cols]
                id_column = next(
                    (column for column in ["mobileOG Entry Name", "mobileOG ID", "Entry Name", "ID"] if column in available_cols),
                    None,
                )
                if id_column is None:
                    self.logger.error("Metadata CSV lacks a mobileOG Entry Name column")
                    return index
                for row in reader:
                    mobileog_id = str(row.get(id_column) or "").strip()
                    if not mobileog_id:
                        continue
                    source_databases: List[str] = []
                    source_classes: Set[str] = set()
                    for column in source_cols:
                        if self._positive_value(row.get(column)):
                            source_databases.append(column)
                            source_classes.add(SOURCE_COLUMN_MAP[column])
                    ordered_classes = [
                        source_class for source_class in SOURCE_CLASS_ORDER if source_class in source_classes
                    ]
                    index[mobileog_id] = {
                        "name": str(row.get("Name") or "").strip(),
                        "annotation": str(row.get("Manual Annotation") or "").strip(),
                        "major_category": _canonical_category(row.get("Major mobileOG Category")),
                        "minor_category": str(row.get("Minor mobileOG Categories") or "").strip(),
                        "database": str(row.get("Database") or "").strip(),
                        "evidence": str(row.get("Evidence") or "").strip(),
                        "taxonomy": str(row.get("Taxonomy") or "").strip(),
                        "source_databases": source_databases,
                        "source_classes": ordered_classes,
                    }
        except (OSError, csv.Error, UnicodeError) as error:
            self.logger.error("Could not read metadata CSV %s: %s", self.metadata_csv, error)
            return {}
        self.logger.info("Loaded %d mobileOG metadata entries", len(index))
        return index

    def check_db(self) -> bool:
        """Return whether the DIAMOND database and metadata are usable."""
        return self.dmnd.exists() and bool(self.metadata)

    @staticmethod
    def _prepare_assembly(assembly_path: Path, working_dir: Path) -> Path:
        """Decompress a gzip assembly into the temporary working directory."""
        if assembly_path.suffix.lower() != ".gz":
            return assembly_path
        target = working_dir / f"{sample_name_for_path(assembly_path)}.fasta"
        with gzip.open(assembly_path, "rt", encoding="utf-8") as source, open(target, "w", encoding="utf-8") as destination:
            shutil.copyfileobj(source, destination)
        return target

    @staticmethod
    def _annotate(assembly_path: Path, working_dir: Path) -> Optional[Path]:
        """Run Prodigal and return the predicted protein FASTA path."""
        working_dir.mkdir(parents=True, exist_ok=True)
        faa_path = working_dir / f"{assembly_path.stem}.faa"
        command = [
            "prodigal",
            "-i", str(assembly_path),
            "-a", str(faa_path),
            "-p", "single",
            "-q",
            "-o", os.devnull,
        ]
        try:
            subprocess.run(command, check=True, capture_output=True, text=True)
        except FileNotFoundError as error:
            raise RuntimeError("Prodigal not found; install Prodigal and ensure it is on PATH") from error
        except subprocess.CalledProcessError as error:
            detail = (error.stderr or error.stdout or "unknown Prodigal error").strip()
            raise RuntimeError(f"Prodigal failed for {assembly_path.name}: {detail}") from error
        return faa_path if faa_path.exists() else None

    def _diamond_search(self, faa_path: Path, threads: int) -> List[BlastHit]:
        """Run DIAMOND blastp and return filtered, metadata-joined hits."""
        command = [
            "diamond", "blastp",
            "--query", str(faa_path),
            "--db", str(self.dmnd),
            "--outfmt", "6", "qseqid", "qtitle", "sseqid", "pident", "length", "qlen", "evalue", "bitscore",
            "--max-target-seqs", "1",
            "--evalue", str(self.max_evalue),
            "--threads", str(threads),
            "--quiet",
        ]
        try:
            result = subprocess.run(command, check=True, capture_output=True, text=True)
        except FileNotFoundError as error:
            raise RuntimeError("DIAMOND not found; install DIAMOND and ensure it is on PATH") from error
        except subprocess.CalledProcessError as error:
            detail = (error.stderr or error.stdout or "unknown DIAMOND error").strip()
            raise RuntimeError(f"DIAMOND failed for {faa_path.name}: {detail}") from error
        if not result.stdout.strip():
            return []

        hits: List[BlastHit] = []
        reader = csv.reader(io.StringIO(result.stdout), delimiter="\t")
        for row in reader:
            if len(row) != 8:
                continue
            qseqid, qtitle, sseqid, pident_text, length_text, qlen_text, evalue_text, bitscore_text = row
            try:
                pident = float(pident_text)
                length = int(length_text)
                qlen = int(qlen_text)
                evalue = float(evalue_text)
                bitscore = float(bitscore_text)
            except ValueError:
                continue
            coverage = (length / qlen) * 100 if qlen > 0 else 0.0
            if pident < self.min_id or coverage < self.min_cov or evalue > self.max_evalue:
                continue
            mobileog_id = self._extract_mobileog_id(sseqid)
            metadata = self.metadata.get(mobileog_id, {})
            parsed = self._parse_qtitle(qtitle)
            hits.append(BlastHit(
                qseqid=qseqid,
                qtitle=qtitle,
                sseqid=sseqid,
                mobileog_id=mobileog_id,
                pident=pident,
                length=length,
                qlen=qlen,
                evalue=evalue,
                bitscore=bitscore,
                orf_start=parsed.get("orf_start"),
                orf_stop=parsed.get("orf_stop"),
                strand=parsed.get("strand", ""),
                partial=parsed.get("partial", ""),
                start_codon=parsed.get("start_codon", ""),
                rbs_motif=parsed.get("rbs_motif", ""),
                rbs_spacer=parsed.get("rbs_spacer", ""),
                gc_content=parsed.get("gc_content"),
                gene_name=metadata.get("name", ""),
                annotation=metadata.get("annotation", ""),
                major_category=metadata.get("major_category", "other"),
                minor_category=metadata.get("minor_category", ""),
                database=metadata.get("database", ""),
                evidence=metadata.get("evidence", ""),
                taxonomy=metadata.get("taxonomy", ""),
                source_databases=list(metadata.get("source_databases", [])),
                source_classes=list(metadata.get("source_classes", [])),
            ))
        hits.sort(key=lambda hit: (hit.bitscore, hit.pident), reverse=True)
        return hits

    @staticmethod
    def _extract_mobileog_id(sseqid: str) -> str:
        """Extract the mobileOG ID from a pipe-delimited DIAMOND subject ID."""
        return str(sseqid).split("|")[0].strip()

    @staticmethod
    def _parse_qtitle(qtitle: str) -> Dict[str, Any]:
        """Parse Prodigal ORF coordinates and annotations from a DIAMOND query title."""
        result: Dict[str, Any] = {
            "orf_start": None,
            "orf_stop": None,
            "strand": "",
            "partial": "",
            "start_codon": "",
            "rbs_motif": "",
            "rbs_spacer": "",
            "gc_content": None,
        }
        parts = qtitle.strip().lstrip(">").split(" # ")
        if len(parts) < 5:
            return result
        try:
            result["orf_start"] = int(parts[1].strip())
            result["orf_stop"] = int(parts[2].strip())
            strand = parts[3].strip()
            result["strand"] = "+" if strand in {"1", "+", "+1"} else "-"
        except (ValueError, IndexError):
            return result
        for item in parts[4].split(";"):
            if "=" not in item:
                continue
            key, value = item.split("=", 1)
            key = key.strip().lower()
            value = value.strip()
            if key == "partial":
                result["partial"] = value
            elif key == "start_type":
                result["start_codon"] = value
            elif key == "rbs_motif":
                result["rbs_motif"] = value
            elif key == "rbs_spacer":
                result["rbs_spacer"] = value
            elif key == "gc_cont":
                try:
                    result["gc_content"] = float(value)
                except ValueError:
                    pass
        return result

    @staticmethod
    def _compute_contig_purity(hits: List[BlastHit]) -> List[Dict[str, Any]]:
        """Compute per-contig source-class composition."""
        if not hits:
            return []
        counts: Dict[str, Dict[str, int]] = {}
        for hit in hits:
            contig = hit.specific_contig
            if contig not in counts:
                counts[contig] = {source_class: 0 for source_class in SOURCE_CLASS_ORDER}
            for source_class in hit.source_classes or ["Multiple"]:
                if source_class in counts[contig]:
                    counts[contig][source_class] += 1
        rows: List[Dict[str, Any]] = []
        for contig, class_counts in counts.items():
            total = sum(class_counts.values())
            if total == 0:
                continue
            row: Dict[str, Any] = {"contig": contig}
            row.update(class_counts)
            row["Total"] = total
            for source_class in SOURCE_CLASS_ORDER:
                row[f"{source_class} %"] = round(class_counts[source_class] / total * 100, 1)
            dominant = max(class_counts.items(), key=lambda item: item[1])
            row["Dominant"] = dominant[0] if dominant[1] > 0 else NOT_ASSIGNED
            rows.append(row)
        rows.sort(key=lambda row: row["Total"], reverse=True)
        return rows

    @staticmethod
    def _is_key_gene(hit: BlastHit) -> bool:
        """Return whether a hit matches a general MGE marker."""
        return _matches_gene(hit.gene_name, KEY_GENES)

    @staticmethod
    def _is_ecc_marker(hit: BlastHit) -> bool:
        """Return whether a hit matches an ECC-associated AmpC marker."""
        return _matches_gene(hit.gene_name, ECC_MARKERS)

    def run(self, assembly_path: Path, diamond_threads: Optional[int] = None) -> SampleResult:
        """Annotate, search, and summarize one assembly."""
        assembly_path = Path(assembly_path)
        sample_name = sample_name_for_path(assembly_path)
        result = SampleResult(sample=sample_name, input_file=str(assembly_path))
        threads = max(1, diamond_threads or self.cpus)
        working_dir = self._make_temp_dir()
        try:
            analysis_path = self._prepare_assembly(assembly_path, working_dir)
            faa_path = self._annotate(analysis_path, working_dir)
            if faa_path is None:
                result.status = "failed"
                result.warnings.append("ORF prediction failed; unable to run MGE detection.")
                return result
            raw_hits = self._diamond_search(faa_path, threads)
        except Exception as error:
            result.status = "failed"
            result.warnings.append(str(error))
            return result
        finally:
            self._release_temp_dir(working_dir)

        result.raw_hits = raw_hits
        result.total_hits = len(raw_hits)
        if not raw_hits:
            result.warnings.append("No mobile genetic element proteins detected above thresholds.")
            result.evidence.append("No mobileOG-db matches found")
            return result

        for hit in raw_hits:
            result.category_hits.setdefault(hit.major_category, []).append(hit)
            if self._is_key_gene(hit):
                result.key_gene_hits.append(hit)
            if self._is_ecc_marker(hit):
                result.ecc_marker_hits.append(hit)
        result.contig_purity = self._compute_contig_purity(raw_hits)
        result.evidence.append(f"{result.total_hits} mobileOG-associated protein(s) matched")

        functional_counts = result.category_counts
        for category in CATEGORY_ORDER + ["other"]:
            count = functional_counts.get(category, 0)
            if count:
                result.evidence.append(f"{CATEGORY_LABELS[category]}: {count}")
        source_counts = result.source_class_counts
        for source_class in SOURCE_CLASS_ORDER:
            count = source_counts.get(source_class, 0)
            if count:
                result.evidence.append(f"Source class {source_class}: {count}")
        if result.key_gene_hits:
            names = sorted({hit.gene_name for hit in result.key_gene_hits if hit.gene_name})
            if names:
                result.evidence.append(f"Key MGE markers: {', '.join(names)}")
        if result.ecc_marker_hits:
            names = sorted({hit.gene_name for hit in result.ecc_marker_hits if hit.gene_name})
            if names:
                result.evidence.append(f"ECC-associated AmpC markers: {', '.join(names)}")
        if functional_counts.get("transfer", 0) >= 5:
            result.warnings.append(
                "Transfer-associated protein signatures detected; these may be consistent with "
                "conjugative machinery. Element-level assignment as an ICE or conjugative plasmid "
                "requires genomic context and co-localization of compatible genes."
            )
        return result


MGETyper = EnteroscopeMGETyper


def _status_badge(result: SampleResult) -> Tuple[str, str]:
    """Return the CSS class and label for a sample status badge."""
    if result.status == "failed":
        return "status-failed", "Failed"
    if result.total_hits > 0:
        return "status-detected", "MGE-associated protein evidence detected"
    return "status-none", NOT_ASSIGNED


def _hit_rows_html(hits: List[BlastHit]) -> str:
    """Render all DIAMOND hits as HTML table rows."""
    if not hits:
        return "<tr><td colspan='12' style='text-align:center;color:#52525b;'>No hits above thresholds</td></tr>"
    rows = []
    for index, hit in enumerate(hits):
        if hit.coverage >= 90.0:
            row_class = "highlight-high"
        elif hit.coverage >= 70.0:
            row_class = "highlight-medium"
        else:
            row_class = ""
        if index == 0:
            row_class = f"top-hit {row_class}".strip()
        start = hit.orf_start if hit.orf_start is not None else "-"
        stop = hit.orf_stop if hit.orf_stop is not None else "-"
        rows.append(
            f"<tr class='{row_class}'>"
            f"<td>{index + 1}</td>"
            f"<td><strong>{_escape(hit.mobileog_id)}</strong></td>"
            f"<td>{_escape(hit.gene_name or '-')}</td>"
            f"<td>{_escape(hit.specific_contig)}</td>"
            f"<td>{_escape(start)}</td>"
            f"<td>{_escape(stop)}</td>"
            f"<td>{_escape(hit.strand or '-')}</td>"
            f"<td>{_escape(hit.major_category)}</td>"
            f"<td>{_escape(hit.minor_category or '-')}</td>"
            f"<td>{hit.pident:.2f}</td>"
            f"<td>{hit.length}/{hit.qlen}</td>"
            f"<td>{hit.coverage:.2f}</td>"
            f"</tr>"
        )
    return "\n".join(rows)


def _category_cards_html(result: SampleResult) -> str:
    """Render functional-category cards for a sample report."""
    blocks = []
    counts = result.category_counts
    for category in CATEGORY_ORDER + ["other"]:
        count = counts.get(category, 0)
        if not count:
            continue
        hits = result.category_hits.get(category, [])
        names = sorted({hit.gene_name for hit in hits if hit.gene_name and hit.gene_name != "NA"})
        cards = "".join(f"<div class='element-card'>{_escape(name)}</div>" for name in names)
        blocks.append(
            f"<h3>{_escape(CATEGORY_LABELS[category])} ({count})</h3>"
            f"<div class='element-grid'>{cards}</div>"
        )
    if not blocks:
        return "<p class='note'>No mobile genetic element proteins detected above thresholds.</p>"
    return "\n".join(blocks)


def _marker_table_html(hits: List[BlastHit], empty_message: str) -> str:
    """Render a compact table for key MGE or ECC marker hits."""
    if not hits:
        return f"<p class='note'>{_escape(empty_message)}</p>"
    rows = []
    for hit in sorted(hits, key=lambda item: (item.gene_name or "", item.specific_contig)):
        start = hit.orf_start if hit.orf_start is not None else "-"
        stop = hit.orf_stop if hit.orf_stop is not None else "-"
        rows.append(
            "<tr>"
            f"<td><strong>{_escape(hit.gene_name)}</strong></td>"
            f"<td>{_escape(hit.major_category)}</td>"
            f"<td>{_escape(hit.mobileog_id)}</td>"
            f"<td>{_escape(hit.specific_contig)}</td>"
            f"<td>{_escape(start)}..{_escape(stop)} ({_escape(hit.strand or '-')})</td>"
            f"<td>{hit.pident:.2f}</td>"
            f"<td>{hit.coverage:.2f}</td>"
            "</tr>"
        )
    return f"""<div class="table-responsive"><table class="detailed-table">
<thead><tr><th>Gene</th><th>Category</th><th>mobileOG ID</th><th>Contig</th><th>Position</th><th>% Identity</th><th>Coverage %</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table></div>"""


def _contig_purity_table_html(result: SampleResult) -> str:
    """Render per-contig source-class composition."""
    if not result.contig_purity:
        return "<p class='note'>No contig source-class composition data available.</p>"
    header_cells = "".join(f"<th>{_escape(source_class)}</th>" for source_class in SOURCE_CLASS_ORDER)
    body_rows = []
    for row in result.contig_purity:
        cells = f"<td><strong>{_escape(row['contig'])}</strong></td>"
        for source_class in SOURCE_CLASS_ORDER:
            count = row.get(source_class, 0)
            percent = row.get(f"{source_class} %", 0.0)
            cells += f"<td>{count} <span style='color:#52525b;font-size:11px;'>({percent:.1f}%)</span></td>"
        cells += f"<td><strong>{row['Total']}</strong></td>"
        cells += f"<td>{_escape(row['Dominant'])}</td>"
        body_rows.append(f"<tr>{cells}</tr>")
    return f"""<div class="table-responsive"><table class="detailed-table">
<thead><tr><th>Contig</th>{header_cells}<th>Total Hits</th><th>Dominant Source Class</th></tr></thead>
<tbody>{''.join(body_rows)}</tbody></table></div>
<p class="note">Counts reflect source-database associations, not reconstructed elements. Multi-label hits are counted once per matched source class; totals may exceed the number of distinct ORFs.</p>"""


def write_sample_html(result: SampleResult, output_dir: Path) -> Path:
    """Write the per-sample Enteroscope MGE HTML report."""
    output_dir.mkdir(parents=True, exist_ok=True)
    badge_class, badge_label = _status_badge(result)
    evidence_items = "".join(f"<li>{_escape(item)}</li>" for item in result.evidence)
    if not evidence_items:
        evidence_items = "<li>No evidence recorded</li>"
    warning_html = ""
    if result.warnings:
        warning_html = "<div class='warning-box'><strong>Warnings:</strong><ul>" + "".join(
            f"<li>{_escape(warning)}</li>" for warning in result.warnings
        ) + "</ul></div>"
    counts = result.category_counts
    source_counts = result.source_class_counts
    all_hits_sorted = sorted(result.raw_hits, key=lambda hit: hit.bitscore, reverse=True)
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>ENTEROSCOPE - {_escape(result.sample)} MGE Report</title>
<style>{REPORT_CSS}</style>
</head>
<body>
<div class="container">
{_report_header(f'MGE Report - {result.sample}')}
<div class="report-section">
<h2>Sample Information</h2>
<div class="metrics-grid">
<div class="metric-card"><div class="metric-label">Sample</div><div class="metric-value" style="font-size:16px;">{_escape(result.sample)}</div></div>
<div class="metric-card"><div class="metric-label">mobileOG-associated hits</div><div class="metric-value">{result.total_hits}</div></div>
<div class="metric-card"><div class="metric-label">Key MGE markers</div><div class="metric-value">{len(result.key_gene_hits)}</div></div>
<div class="metric-card"><div class="metric-label">ECC-associated markers</div><div class="metric-value">{len(result.ecc_marker_hits)}</div></div>
</div>
<p><strong>Status:</strong> <span class="status-badge {badge_class}">{_escape(badge_label)}</span></p>
<p class="note">Input: {_escape(result.input_file)}</p>
</div>
<div class="report-section">
<h2>MGE-associated Protein Evidence</h2>
<div class="interpretation-box"><strong>Interpretation note:</strong> mobileOG-db identifies protein families associated with mobile genetic element biology. Individual matches represent MGE-associated protein signatures and should not be interpreted as independent mobile genetic elements. Multiple proteins from the same element may generate multiple hits, and some families, particularly replication, recombination, and repair proteins, also occur in the bacterial chromosome. Element-level inference requires genomic context, co-localization of compatible genes, and complementary analyses where appropriate.</div>
<h3>Evidence</h3>
<ul style="margin-left:20px;line-height:1.8;">{evidence_items}</ul>
{warning_html}
</div>
<div class="report-section">
<h2>Functional Category Breakdown</h2>
<div class="metrics-grid">
<div class="metric-card"><div class="metric-label">Integration</div><div class="metric-value">{counts.get('integration/excision', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Transfer</div><div class="metric-value">{counts.get('transfer', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Stability</div><div class="metric-value">{counts.get('stability/transfer/defense', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Phage</div><div class="metric-value">{counts.get('phage', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Replication</div><div class="metric-value">{counts.get('replication/recombination/repair', 0)}</div></div>
</div>
<p class="note">Functional categories are inherited from mobileOG-db and indicate association with MGE-related protein families. A transfer classification does not by itself prove horizontal transfer.</p>
</div>
<div class="report-section">
<h2>Source-class Association Breakdown</h2>
<div class="metrics-grid">
<div class="metric-card"><div class="metric-label">IS-associated</div><div class="metric-value">{source_counts.get('Insertion sequences', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Integrative elements</div><div class="metric-value">{source_counts.get('Integrative elements', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Plasmid-associated</div><div class="metric-value">{source_counts.get('Plasmids', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Phage-associated</div><div class="metric-value">{source_counts.get('Bacteriophages', 0)}</div></div>
<div class="metric-card"><div class="metric-label">Multi-source</div><div class="metric-value">{source_counts.get('Multiple', 0)}</div></div>
</div>
</div>
<div class="report-section">
<h2>Contig Source-class Composition</h2>
{_contig_purity_table_html(result)}
</div>
<div class="report-section">
<h2>Key MGE-associated Markers</h2>
{_marker_table_html(result.key_gene_hits, 'No general MGE marker genes detected.')}
</div>
<div class="report-section">
<h2>ECC-associated AmpC Markers</h2>
{_marker_table_html(result.ecc_marker_hits, 'No ECC-associated AmpC markers detected. These markers are annotations, not proof of mobility.')}
</div>
<div class="report-section">
<h2>Detected Protein Families by Functional Category</h2>
{_category_cards_html(result)}
</div>
<div class="report-section">
<h2>All mobileOG-db Hits</h2>
<div class="table-responsive" style="max-height:600px;overflow-y:auto;">
<table class="detailed-table">
<thead><tr><th>Rank</th><th>mobileOG ID</th><th>Gene</th><th>Contig</th><th>Start</th><th>Stop</th><th>Strand</th><th>Major Category</th><th>Minor Category</th><th>% Identity</th><th>Align/Qlen</th><th>Coverage %</th></tr></thead>
<tbody>{_hit_rows_html(all_hits_sorted)}</tbody>
</table>
</div>
<p class="note">Rows with at least 90% query coverage are green; rows with at least 70% coverage are amber. The first row is the highest-bitscore hit.</p>
</div>
{_report_footer()}
</div>
{QUOTE_SCRIPT}
</body>
</html>
"""
    path = output_dir / f"{result.sample}_mge.html"
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(html_content)
    return path


def _tsv_value(value: Any) -> str:
    """Convert a value to a single-line TSV field."""
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_summary_tsv(results: List[SampleResult], output_path: Path) -> None:
    """Write one aggregate summary row per sample."""
    columns = [
        "sample", "total_hits", "key_genes", "ecc_markers",
        "functional_integration", "functional_transfer", "functional_stability",
        "functional_phage", "functional_replication",
        "source_IS", "source_integrative", "source_plasmid",
        "source_bacteriophage", "source_multiple", "detected_elements", "status",
    ]
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for result in results:
            counts = result.category_counts
            source = result.source_class_counts
            row = [
                result.sample,
                result.total_hits,
                len(result.key_gene_hits),
                len(result.ecc_marker_hits),
                counts.get("integration/excision", 0),
                counts.get("transfer", 0),
                counts.get("stability/transfer/defense", 0),
                counts.get("phage", 0),
                counts.get("replication/recombination/repair", 0),
                source.get("Insertion sequences", 0),
                source.get("Integrative elements", 0),
                source.get("Plasmids", 0),
                source.get("Bacteriophages", 0),
                source.get("Multiple", 0),
                result.elements_summary,
                result.status,
            ]
            handle.write("\t".join(_tsv_value(value) for value in row) + "\n")


def write_all_hits_tsv(results: List[SampleResult], output_path: Path) -> None:
    """Write one gene-level row per mobileOG hit across all samples."""
    columns = [
        "Sample", "Rank", "mobileOG_ID", "Gene", "Contig", "Start", "Stop", "Strand",
        "Major_Category", "Minor_Category", "Percent_Identity", "Align_Over_Qlen", "Coverage_Percent",
    ]
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for result in results:
            sorted_hits = sorted(result.raw_hits, key=lambda hit: hit.bitscore, reverse=True)
            for rank, hit in enumerate(sorted_hits, 1):
                start = hit.orf_start if hit.orf_start is not None else "-"
                stop = hit.orf_stop if hit.orf_stop is not None else "-"
                row = [
                    result.sample,
                    rank,
                    hit.mobileog_id,
                    hit.gene_name or "-",
                    hit.specific_contig,
                    start,
                    stop,
                    hit.strand or "-",
                    hit.major_category or "",
                    hit.minor_category or "-",
                    f"{hit.pident:.2f}",
                    f"{hit.length}/{hit.qlen}",
                    f"{hit.coverage:.2f}",
                ]
                handle.write("\t".join(_tsv_value(value) for value in row) + "\n")


def write_summary_json(results: List[SampleResult], output_path: Path) -> None:
    """Write the combined JSON summary for all samples."""
    payload = {
        "metadata": {
            "tool": "Enteroscope MGEFinder",
            "version": "1.2.0",
            "database": "mobileOG-db",
            "analysis_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "interpretation": {
                "hit_definition": "mobileOG-associated protein hit",
                "element_definition": "Individual protein hits do not represent independent mobile genetic elements",
                "element_level_inference": False,
                "ecc_marker_note": "ECC-associated AmpC markers are annotations and are not interpreted as proof of mobility.",
                "caveats": [
                    "Multiple proteins from the same mobile element may generate multiple hits.",
                    "Some mobileOG-db families also occur in the bacterial chromosome.",
                    "A single protein may match multiple source databases and be counted in more than one source class.",
                    "Element-level inference requires genomic context and co-localization of compatible MGE-associated genes.",
                ],
            },
        },
        "samples": [],
    }
    for result in results:
        payload["samples"].append({
            "sample": result.sample,
            "status": result.status,
            "input_file": result.input_file,
            "mobileog_hits": result.total_hits,
            "category_counts": result.category_counts,
            "source_class_counts": result.source_class_counts,
            "key_mge_associated_genes": sorted({hit.gene_name for hit in result.key_gene_hits if hit.gene_name}),
            "ecc_associated_markers": sorted({hit.gene_name for hit in result.ecc_marker_hits if hit.gene_name}),
            "detected_elements": result.elements_summary,
            "evidence": result.evidence,
            "warnings": result.warnings,
            "contig_source_class_composition": result.contig_purity,
        })
    with open(output_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def write_summary_html(results: List[SampleResult], output_path: Path, elapsed: float) -> None:
    """Write the Enteroscope batch summary HTML report."""
    total = len(results)
    failed = sum(1 for result in results if result.status == "failed")
    with_mges = sum(1 for result in results if result.status != "failed" and result.total_hits > 0)
    without_mges = total - with_mges - failed
    total_hits = sum(result.total_hits for result in results)
    total_key = sum(len(result.key_gene_hits) for result in results)
    total_ecc = sum(len(result.ecc_marker_hits) for result in results)
    rows = []
    for result in results:
        badge_class, _ = _status_badge(result)
        if result.status == "failed":
            badge_label = "Failed"
        elif result.total_hits > 0:
            badge_label = str(result.total_hits)
        else:
            badge_label = NOT_ASSIGNED
        counts = result.category_counts
        source = result.source_class_counts
        rows.append(
            "<tr>"
            f"<td><strong>{_escape(result.sample)}</strong></td>"
            f"<td><span class='{badge_class}'>{_escape(badge_label)}</span></td>"
            f"<td>{counts.get('integration/excision', 0)}</td>"
            f"<td>{counts.get('transfer', 0)}</td>"
            f"<td>{counts.get('stability/transfer/defense', 0)}</td>"
            f"<td>{counts.get('phage', 0)}</td>"
            f"<td>{counts.get('replication/recombination/repair', 0)}</td>"
            f"<td>{source.get('Insertion sequences', 0)}</td>"
            f"<td>{source.get('Integrative elements', 0)}</td>"
            f"<td>{source.get('Plasmids', 0)}</td>"
            f"<td>{source.get('Bacteriophages', 0)}</td>"
            f"<td>{len(result.key_gene_hits)}</td>"
            f"<td>{len(result.ecc_marker_hits)}</td>"
            "</tr>"
        )
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>ENTEROSCOPE - MGE Batch Summary</title>
<style>{REPORT_CSS}</style>
</head>
<body>
<div class="container" style="max-width:1900px;">
{_report_header('MGE Batch Summary')}
<div class="report-section">
<h2>MGE-associated Protein Summary</h2>
<div class="stats-grid">
<div class="stat-card"><div class="stat-value">{total}</div><div class="stat-label">TOTAL SAMPLES</div></div>
<div class="stat-card"><div class="stat-value">{with_mges}</div><div class="stat-label">WITH MOBILEOG HITS</div></div>
<div class="stat-card"><div class="stat-value">{without_mges}</div><div class="stat-label">WITHOUT MOBILEOG HITS</div></div>
<div class="stat-card"><div class="stat-value">{failed}</div><div class="stat-label">FAILED SAMPLES</div></div>
<div class="stat-card"><div class="stat-value">{total_hits}</div><div class="stat-label">TOTAL MOBILEOG HITS</div></div>
<div class="stat-card"><div class="stat-value">{total_key}</div><div class="stat-label">KEY MGE MARKERS</div></div>
<div class="stat-card"><div class="stat-value">{total_ecc}</div><div class="stat-label">ECC-ASSOCIATED MARKERS</div></div>
<div class="stat-card"><div class="stat-value">{elapsed:.1f}s</div><div class="stat-label">RUNTIME</div></div>
</div>
<div class="interpretation-box"><strong>Interpretation note:</strong> Individual mobileOG matches are protein-family signatures, not independent reconstructed mobile genetic elements. Element-level inference requires genomic context and co-localization of compatible genes. ECC-associated AmpC markers are reported separately and are not interpreted as proof of mobility.</div>
</div>
<div class="report-section">
<h2>Detailed Results</h2>
<div class="table-responsive" style="max-height:700px;overflow-y:auto;">
<table class="results-table">
<thead><tr><th>Sample</th><th>Status / Hits</th><th>Integr.</th><th>Transfer</th><th>Stab.</th><th>Phage</th><th>Repl.</th><th>IS-assoc.</th><th>ICE-assoc.</th><th>Plasmid-assoc.</th><th>Phage-assoc.</th><th>Key MGE</th><th>ECC markers</th></tr></thead>
<tbody>{''.join(rows)}</tbody>
</table>
</div>
<p class="note">Counts reflect mobileOG-db family and source-database associations, not reconstructed elements. Multi-label hits may be counted in more than one source class.</p>
</div>
{_report_footer()}
</div>
{QUOTE_SCRIPT}
</body>
</html>
"""
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write(html_content)


def _resolve_batch_plan(
    total_cpus: int,
    n_jobs: int,
    ram_gb: float,
    user_workers: Optional[int] = None,
) -> Tuple[int, int]:
    """Return workers and DIAMOND threads per worker within the CPU budget."""
    total_cpus = max(1, int(total_cpus))
    n_jobs = max(1, int(n_jobs))
    ram_workers = max(1, int(ram_gb / 1.5)) if ram_gb > 0 else 1
    workers = max(1, min(total_cpus, n_jobs, ram_workers))
    if user_workers is not None:
        workers = max(1, min(int(user_workers), total_cpus, n_jobs, ram_workers))
    threads_per_worker = max(1, total_cpus // workers)
    return workers, threads_per_worker


def _process_one(typer: EnteroscopeMGETyper, fasta_path: Path, diamond_threads: int) -> SampleResult:
    """Run the typer on one assembly in a worker thread."""
    return typer.run(fasta_path, diamond_threads=diamond_threads)


def _failed_result(fasta_path: Path, message: str) -> SampleResult:
    """Create a failed sample result for batch reporting."""
    return SampleResult(
        sample=sample_name_for_path(fasta_path),
        input_file=str(fasta_path),
        status="failed",
        warnings=[message],
    )


def _expand_inputs(values: List[str]) -> Tuple[List[Path], List[str]]:
    """Expand input paths and glob patterns, returning paths and missing values."""
    paths: List[Path] = []
    missing: List[str] = []
    for value in values:
        candidate = Path(value)
        if candidate.is_file():
            paths.append(candidate)
            continue
        matches = [Path(match) for match in glob.glob(value) if Path(match).is_file()]
        if matches:
            paths.extend(matches)
        else:
            missing.append(value)
    unique_paths = list({str(path): path for path in paths}.values())
    return unique_paths, missing


def main() -> None:
    """Command-line entry point."""
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
    parser = argparse.ArgumentParser(
        description="Enteroscope mobile genetic element detection with Prodigal, DIAMOND, and mobileOG-db",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-i", "--input", nargs="+", required=True, help="Input FASTA files or glob patterns")
    parser.add_argument("-d", "--output-dir", required=True, help="Top-level output directory")
    parser.add_argument("-db_dir", "--database-dir", required=True, help="Directory containing the .dmnd and metadata CSV")
    parser.add_argument("-p", "--prefix", default="enteroscope_mge", help="Prefix for batch summary files")
    parser.add_argument("--min-id", type=float, default=80.0, help="Minimum percent identity for a DIAMOND hit")
    parser.add_argument("--min-cov", type=float, default=60.0, help="Minimum query coverage for a DIAMOND hit")
    parser.add_argument("--max-evalue", type=float, default=1e-20, help="Maximum e-value for a DIAMOND hit")
    parser.add_argument("--cpus", "-c", type=int, default=None, help="Total CPU core budget")
    parser.add_argument("--workers", "-w", type=int, default=None, help="Override concurrent worker count")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    start = time.time()
    try:
        typer = EnteroscopeMGETyper(
            Path(args.database_dir),
            min_id=args.min_id,
            min_cov=args.min_cov,
            max_evalue=args.max_evalue,
            cpus=args.cpus,
        )
    except FileNotFoundError as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
    if not typer.check_db():
        print(f"Error: mobileOG-db .dmnd or readable metadata missing in {args.database_dir}", file=sys.stderr)
        sys.exit(1)

    print(f"Using DIAMOND database: {typer.dmnd.name}")
    print(f"Using metadata: {typer.metadata_csv.name}")
    print(f"Loaded {len(typer.metadata)} mobileOG entries")
    print(f"System resources: {typer.cpus} CPU cores | {typer.available_ram:.1f} GB available RAM")

    fasta_paths, missing = _expand_inputs(args.input)
    for value in missing:
        print(f"Skipping missing input: {value}")
    if not fasta_paths:
        print("No samples processed.", file=sys.stderr)
        sys.exit(1)

    workers, threads_per_worker = _resolve_batch_plan(
        total_cpus=typer.cpus,
        n_jobs=len(fasta_paths),
        ram_gb=typer.available_ram,
        user_workers=args.workers,
    )
    if len(fasta_paths) == 1 or workers == 1:
        print(f"Batch plan: sequential (1 worker x {threads_per_worker} thread(s) per worker)")
    else:
        print(f"Batch plan: {workers} concurrent worker(s) x {threads_per_worker} thread(s) per worker")
    print(f"Total thread budget: {workers * threads_per_worker} of {typer.cpus} available cores")

    results: List[SampleResult] = []
    if workers == 1 or len(fasta_paths) == 1:
        for fasta in fasta_paths:
            print(f"Processing {fasta.name} ...")
            try:
                result = typer.run(fasta, diamond_threads=threads_per_worker)
            except Exception as error:
                result = _failed_result(fasta, str(error))
            results.append(result)
            write_sample_html(result, output_dir / result.sample)
            print(f"  {result.sample}: {result.total_hits} mobileOG hit(s) | {len(result.key_gene_hits)} key MGE marker(s) | {result.status}")
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = {
                executor.submit(_process_one, typer, fasta, threads_per_worker): fasta
                for fasta in fasta_paths
            }
            for future in as_completed(futures):
                fasta = futures[future]
                try:
                    result = future.result()
                except Exception as error:
                    result = _failed_result(fasta, str(error))
                results.append(result)
                write_sample_html(result, output_dir / result.sample)
                print(f"  {result.sample}: {result.total_hits} mobileOG hit(s) | {len(result.key_gene_hits)} key MGE marker(s) | {result.status}")

    if not results:
        print("No samples processed successfully.", file=sys.stderr)
        sys.exit(1)
    results.sort(key=lambda result: result.sample)
    write_summary_tsv(results, output_dir / f"{args.prefix}_summary.tsv")
    write_all_hits_tsv(results, output_dir / f"{args.prefix}_all_hits.tsv")
    write_summary_json(results, output_dir / f"{args.prefix}_summary.json")
    write_summary_html(results, output_dir / f"{args.prefix}_summary.html", time.time() - start)

    elapsed = time.time() - start
    total_hits_written = sum(result.total_hits for result in results)
    print(f"\nResults written to {output_dir}")
    print(f"  {args.prefix}_summary.tsv")
    print(f"  {args.prefix}_all_hits.tsv ({total_hits_written} gene-level hits)")
    print(f"  {args.prefix}_summary.json")
    print(f"  {args.prefix}_summary.html")
    print("  <sample>/<sample>_mge.html")
    print(f"Completed {len(results)} sample(s) in {elapsed:.1f} seconds")
    if all(result.status == "failed" for result in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
