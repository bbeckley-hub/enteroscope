#!/usr/bin/env python3
"""
EnteroScope — Unified Orchestrator for Enterobacter cloacae complex Analysis
===========================================================================
Author:  Brown Beckley <brownbeckley94@gmail.com>
GitHub:  bbeckley-hub
Affiliation: University of Ghana Medical School - Department of Medical Biochemistry
Version: 1.0.0

Modules (under modules/):
  qc_module           — FASTA QC + fastANI species confirmation
  mlst_module         — MLST (PubMLST ecloacae scheme)
  hsp60_module        — hsp60 cluster typing (Sutton / Wu references)
  amr_module          — AMRFinderPlus AMR gene + point-mutation calls
  abricate_module     — ARG-ANNOT / CARD / MEGARes / NCBI / ResFinder / VFDB /
                        PlasmidFinder / BacMet2 gene screening
  mge_module          — mobileOG-db MGE profiling
  gene_centric_module — comprehensive + ultimate gene-centric reporter
  sample_centric_module — sample-centric isolate-box reporter

All work happens in /tmp; batch summaries are consolidated into
<output_dir>/EnteroScope_final_report/. HPC- and Docker-friendly:
temporary paths honour --tmpdir, $ENTEROSCOPE_TMPDIR, and $TMPDIR;
DB paths honour the ENTEROSCOPE_*_DB and ENTEROSCOPE_*_MODULE_PATH
environment variables. Temporary directories are removed on exit and
on Ctrl+C.
"""

import os
import sys
import glob
import gzip
import shutil
import signal
import atexit
import random
import argparse
import logging
import tempfile
import subprocess
import traceback
import urllib.request
import zipfile
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Tuple, Optional
from concurrent.futures import ThreadPoolExecutor, as_completed

__version__ = "1.2.0"

AUTHOR_NAME = "Brown Beckley"
AUTHOR_EMAIL = "brownbeckley94@gmail.com"
AUTHOR_AFFILIATION = (
    "University of Ghana Medical School - Department of Medical Biochemistry"
)


# ======================================================================
# Canonical output directory names
# ======================================================================

DIR_FASTA_QC     = "fasta_qc_results"
DIR_MLST         = "mlst_results"
DIR_HSP60        = "hsp60_results"
DIR_AMR          = "amrfinder_results"
DIR_ABRICATE     = "abricate_results"
DIR_MGE          = "mge_results"
DIR_FINAL        = "EnteroScope_final_report"
DIR_GENE_CENTRIC = "ENTEROSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS"
DIR_SAMPLE_CENTRIC = "ENTEROSCOPE_ULTIMATE_SAMPLE_CENTRIC_REPORTS"

ALL_MODULE_DIRS = [
    DIR_FASTA_QC, DIR_MLST, DIR_HSP60, DIR_AMR, DIR_ABRICATE, DIR_MGE,
]

CITATION_LINES = [
    "Beckley B. EnteroScope: a gene-centric computational pipeline for rapid",
    "surveillance and genotyping of Enterobacter cloacae complex. GitHub 2026.",
    "https://github.com/bbeckley-hub/enteroscope",
]

# ======================================================================
# Summary-file whitelist per module
# ======================================================================
#
# Used by _copy_module_results at report_level in ('summary', 'final').
# Files matching these glob patterns are the only ones retained in the
# output directory. Everything else (AMRFinder+ DB files, per-sample HTMLs,
# per-sample raw TSVs, test fixtures) is filtered out.
#
# 'full' report level bypasses this whitelist and copies everything
# recursively (for debugging).
#
# Patterns are matched against basename only (fnmatch).
SUMMARY_WHITELIST = {
    'fasta_qc_results': [
        'FASTA_QC_summary.*',
        'FASTA_QC_species_*.txt',
    ],
    'mlst_results': [
        'mlst_summary.*',
    ],
    'hsp60_results': [
        'hsp60_summary.*',
        'hsp60_contigs.tsv',
    ],
    'amrfinder_results': [
        'amrfinder_summary.*',
        'amrfinder_statistics_summary.tsv',
        'amrfinder_master_summary.json',
        'mutation_summary.*',
        'mutation_master_summary.json',
    ],
    'abricate_results': [
        '*_abricate_summary.tsv',
        '*_summary_report.html',
        'abricate_master_summary.json',
    ],
    'mge_results': [
        'enteroscope_mge_summary.*',
        'enteroscope_mge_all_hits.tsv',
    ],
}


# ======================================================================
# Reporter input files — canonical summary files only
# ======================================================================
#
# The reporters read by explicit filename (sample-centric) or by
# first-match glob (gene-centric). Globbing fails because sorted() puts
# per-sample GCA_*.html before *_summary*.html, so the parsers get
# tables without the summary columns → 0 samples.
#
# Staging ONLY these canonical files sidesteps the issue entirely.
REPORTER_SUMMARY_TSVS = [
    (DIR_MLST,      'mlst_summary.tsv'),
    (DIR_HSP60,     'hsp60_summary.tsv'),
    (DIR_HSP60,     'hsp60_contigs.tsv'),
    (DIR_FASTA_QC,  'FASTA_QC_summary.tsv'),
    (DIR_AMR,       'amrfinder_summary.tsv'),
    (DIR_MGE,       'enteroscope_mge_summary.tsv'),
    (DIR_MGE,       'enteroscope_mge_all_hits.tsv'),
    (DIR_ABRICATE,  'argannot_abricate_summary.tsv'),
    (DIR_ABRICATE,  'bacmet2_abricate_summary.tsv'),
    (DIR_ABRICATE,  'card_abricate_summary.tsv'),
    (DIR_ABRICATE,  'megares_abricate_summary.tsv'),
    (DIR_ABRICATE,  'ncbi_abricate_summary.tsv'),
    (DIR_ABRICATE,  'plasmidfinder_abricate_summary.tsv'),
    (DIR_ABRICATE,  'resfinder_abricate_summary.tsv'),
    (DIR_ABRICATE,  'vfdb_abricate_summary.tsv'),
]

REPORTER_SUMMARY_HTMLS = [
    (DIR_MLST,      'mlst_summary.html'),
    (DIR_HSP60,     'hsp60_summary.html'),
    (DIR_FASTA_QC,  'FASTA_QC_summary.html'),
    (DIR_AMR,       'amrfinder_summary_report.html'),
    (DIR_MGE,       'enteroscope_mge_summary.html'),
    (DIR_ABRICATE,  'argannot_summary_report.html'),
    (DIR_ABRICATE,  'bacmet2_summary_report.html'),
    (DIR_ABRICATE,  'card_summary_report.html'),
    (DIR_ABRICATE,  'megares_summary_report.html'),
    (DIR_ABRICATE,  'ncbi_summary_report.html'),
    (DIR_ABRICATE,  'plasmidfinder_summary_report.html'),
    (DIR_ABRICATE,  'resfinder_summary_report.html'),
    (DIR_ABRICATE,  'vfdb_summary_report.html'),
]


# ======================================================================
# Terminal colours
# ======================================================================

class Color:
    RESET  = '\033[0m'
    BOLD   = '\033[1m'
    DIM    = '\033[2m'
    RED    = '\033[31m'
    GREEN  = '\033[32m'
    YELLOW = '\033[33m'
    BLUE   = '\033[34m'
    MAGENTA = '\033[35m'
    CYAN   = '\033[36m'
    WHITE  = '\033[37m'
    BRIGHT_RED     = '\033[91m'
    BRIGHT_GREEN   = '\033[92m'
    BRIGHT_YELLOW  = '\033[93m'
    BRIGHT_BLUE    = '\033[94m'
    BRIGHT_MAGENTA = '\033[95m'
    BRIGHT_CYAN    = '\033[96m'
    BRIGHT_WHITE   = '\033[97m'


class ColoredHelpFormatter(argparse.HelpFormatter):
    """ANSI-coloured help formatter."""

    HEADER = '\033[95m'
    BLUE   = '\033[94m'
    GREEN  = '\033[92m'
    YELLOW = '\033[93m'
    RED    = '\033[91m'
    CYAN   = '\033[96m'
    BOLD   = '\033[1m'
    RESET  = '\033[0m'

    def _format_usage(self, usage, actions, groups, prefix):
        s = super()._format_usage(usage, actions, groups, prefix)
        return f"{self.GREEN}{self.BOLD}usage: {self.RESET}{s}" if s else s

    def _format_action(self, action):
        s = super()._format_action(action)
        if not s:
            return s
        out = []
        for line in s.split('\n'):
            if line.strip():
                if line.lstrip().startswith('-'):
                    parts = line.split('  ', 1)
                    if len(parts) == 2:
                        out.append(
                            f"  {self.CYAN}{parts[0].strip()}{self.RESET}  {parts[1]}"
                        )
                    else:
                        out.append(f"  {self.CYAN}{line.strip()}{self.RESET}")
                else:
                    out.append(f"  {self.YELLOW}{line}{self.RESET}")
            else:
                out.append(line)
        return '\n'.join(out)

    def _format_text(self, text):
        return f"{self.BLUE}{text}{self.RESET}" if text else text

    def start_section(self, heading):
        super().start_section(f"{self.BOLD}{self.GREEN}{heading}{self.RESET}")


# ======================================================================
# Orchestrator
# ======================================================================

class EnteroScopeOrchestrator:
    """Coordinate module runs, temp management, DB pulls, report consolidation."""

    # ---------------------------------------------------------------
    # Construction
    # ---------------------------------------------------------------
    def __init__(self, quiet: bool = False, keep_temp: bool = False,
                 tmpdir: Optional[str] = None):
        self.base_dir = Path(__file__).parent
        self.quiet = quiet
        self.keep_temp = keep_temp
        self.logger: Optional[logging.Logger] = None
        self.user_output_dir: Optional[Path] = None
        self.temp_dirs: List[str] = []
        self.module_times: Dict[str, float] = {}
        self.running = True
        self.report_level = 'summary'
        self.warnings: List[str] = []
        self.errors: List[str] = []

        if tmpdir:
            self.tmp_root = Path(tmpdir)
            self.tmp_root.mkdir(parents=True, exist_ok=True)
        else:
            self.tmp_root = None

        self.quotes = self._get_science_quotes()
        self.quote_colors = [
            Color.BRIGHT_CYAN, Color.BRIGHT_GREEN, Color.BRIGHT_YELLOW,
            Color.BRIGHT_MAGENTA, Color.BRIGHT_BLUE, Color.BRIGHT_RED,
            Color.CYAN, Color.GREEN, Color.YELLOW, Color.MAGENTA,
        ]

        self.module_subtitles = {
            'QC':    'FASTA QC + fastANI species confirmation',
            'MLST':  'Multi-Locus Sequence Typing (PubMLST ecloacae)',
            'hsp60': 'hsp60 cluster typing (Sutton / Wu references)',
            'AMR':   'AMRFinderPlus AMR + point-mutation detection',
            'ABRicate': 'ARG-ANNOT / CARD / MEGARes / NCBI / ResFinder / VFDB / PlasmidFinder / BacMet2',
            'MGE':   'mobileOG-db mobile genetic element profiling',
            'Gene-centric Reporter':  'Comprehensive + ultimate gene-centric integration',
            'Sample-centric Reporter': 'Interactive isolate-centric report',
        }

        self.module_output_map = {
            'qc_module':        DIR_FASTA_QC,
            'mlst_module':      DIR_MLST,
            'hsp60_module':     DIR_HSP60,
            'amr_module':       DIR_AMR,
            'abricate_module':  DIR_ABRICATE,
            'mge_module':       DIR_MGE,
        }

        signal.signal(signal.SIGINT, self._signal_handler)
        signal.signal(signal.SIGTERM, self._signal_handler)
        atexit.register(self._cleanup_temp_dirs)

    # ---------------------------------------------------------------
    # Signal handling & temp cleanup
    # ---------------------------------------------------------------
    def _signal_handler(self, signum, frame):
        self.print_warning(f"Received signal {signum}. Cleaning up and exiting...")
        self.running = False
        self._cleanup_temp_dirs()
        sys.exit(1)

    def _cleanup_temp_dirs(self):
        if self.keep_temp:
            self.print_info("Keeping temporary directories (--keep-temp set).")
            return
        for d in list(self.temp_dirs):
            if d and Path(d).exists():
                shutil.rmtree(d, ignore_errors=True)
                if self.logger:
                    self.logger.info(f"Removed temporary directory: {d}")
        self.temp_dirs = []

    def _mkdtemp(self, prefix: str) -> str:
        """Create a temp dir, honouring --tmpdir, $ENTEROSCOPE_TMPDIR, $TMPDIR."""
        if self.tmp_root:
            return tempfile.mkdtemp(prefix=prefix, dir=str(self.tmp_root))
        env_tmp = os.environ.get("ENTEROSCOPE_TMPDIR")
        if env_tmp:
            Path(env_tmp).mkdir(parents=True, exist_ok=True)
            return tempfile.mkdtemp(prefix=prefix, dir=env_tmp)
        return tempfile.mkdtemp(prefix=prefix)

    def _register_temp(self, path: str) -> str:
        self.temp_dirs.append(path)
        return path

    # ---------------------------------------------------------------
    # Console helpers
    # ---------------------------------------------------------------
    def _print(self, message: str, color: str = Color.RESET,
               bold: bool = False, force: bool = False):
        if self.quiet and not force:
            return
        style = Color.BOLD if bold else ''
        print(f"{style}{color}{message}{Color.RESET}")

    def print_info(self, m):
        if not self.quiet:
            print(f"{Color.CYAN}[i]{Color.RESET} {m}")
        if self.logger:
            self.logger.info(m)

    def print_success(self, m):
        if not self.quiet:
            print(f"{Color.BRIGHT_GREEN}✓{Color.RESET} {m}")
        if self.logger:
            self.logger.info(f"SUCCESS: {m}")

    def print_warning(self, m):
        if not self.quiet:
            print(f"{Color.BRIGHT_YELLOW}⚠{Color.RESET} {m}")
        if self.logger:
            self.logger.warning(m)
        self.warnings.append(m)

    def print_error(self, m):
        print(f"{Color.BRIGHT_RED}✗{Color.RESET} {m}")
        if self.logger:
            self.logger.error(m)
        self.errors.append(m)

    def print_banner(self):
        if self.quiet:
            return
        width = 80
        print()
        print(f"{Color.BOLD}{Color.BRIGHT_GREEN}{'═' * width}{Color.RESET}")
        print(f"{Color.BOLD}{Color.BRIGHT_GREEN}"
              f"{'ENTEROSCOPE — Enterobacter cloacae complex surveillance'.center(width)}"
              f"{Color.RESET}")
        print(f"{Color.BOLD}{Color.BRIGHT_GREEN}{'═' * width}{Color.RESET}")
        print(f"{Color.BRIGHT_YELLOW}  Author: {AUTHOR_NAME} <{AUTHOR_EMAIL}>{Color.RESET}")
        print(f"{Color.DIM}{Color.BRIGHT_WHITE}  {AUTHOR_AFFILIATION}{Color.RESET}")
        print(f"{Color.DIM}{Color.BRIGHT_WHITE}  Version: {__version__}{Color.RESET}")
        print(f"{Color.BOLD}{Color.BRIGHT_GREEN}{'═' * width}{Color.RESET}")
        print()

    def display_module_header(self, title: str, subtitle: str = ""):
        if self.quiet:
            return
        width = 80
        line = f"{Color.BOLD}{Color.BRIGHT_MAGENTA}{'─' * width}{Color.RESET}"
        print(line)
        print(f"{Color.BOLD}{Color.BRIGHT_CYAN}  ▸ {title}{Color.RESET}")
        if subtitle:
            print(f"{Color.DIM}{Color.WHITE}    {subtitle}{Color.RESET}")
        print(line)

    # ---------------------------------------------------------------
    # Science quotes
    # ---------------------------------------------------------------
    def _get_science_quotes(self) -> List[Dict[str, str]]:
        return [
            {"quote": "Enterobacter cloacae: an underestimated but resilient pathogen.",
             "author": "ESCAPE AMR Team"},
            {"quote": "The important thing is not to stop questioning.",
             "author": "Albert Einstein"},
            {"quote": "Science is not only a disciple of reason but also one of romance and passion.",
             "author": "Stephen Hawking"},
            {"quote": "Somewhere, something incredible is waiting to be known.",
             "author": "Carl Sagan"},
            {"quote": "Nothing in life is to be feared, it is only to be understood.",
             "author": "Marie Curie"},
            {"quote": "In science, there are no shortcuts to truth.",
             "author": "Karl Popper"},
            {"quote": "Science knows no country, because knowledge belongs to humanity.",
             "author": "Louis Pasteur"},
            {"quote": "The good thing about science is that it's true whether or not you believe in it.",
             "author": "Neil deGrasse Tyson"},
            {"quote": "Antibiotic resistance is a ticking time bomb.",
             "author": "Sally Davies"},
            {"quote": "Microbes are the dark matter of the biological world.",
             "author": "Jack Gilbert"},
            {"quote": "It is not the strongest of the species that survives, but the one most responsive to change.",
             "author": "Charles Darwin"},
            {"quote": "The greatest enemy of knowledge is not ignorance, it is the illusion of knowledge.",
             "author": "Stephen Hawking"},
            {"quote": "One microgram of truth can neutralise tonnes of lies.",
             "author": "Carl Sagan"},
            {"quote": "The science of today is the technology of tomorrow.",
             "author": "Edward Teller"},
            {"quote": "Research is what I'm doing when I don't know what I'm doing.",
             "author": "Wernher von Braun"},
            {"quote": "Without data, you're just another person with an opinion.",
             "author": "W. Edwards Deming"},
        ]

    def display_daily_quote(self):
        """Rotate through quotes by day-of-year — same quote all day, next day moves on."""
        if self.quiet or not self.quotes:
            return
        idx = datetime.now().timetuple().tm_yday % len(self.quotes)
        q = self.quotes[idx]
        col = self.quote_colors[idx % len(self.quote_colors)]
        print(f"{Color.DIM}{'─' * 80}{Color.RESET}")
        print(f"{col}{Color.BOLD}   \"{q['quote']}\"{Color.RESET}")
        print(f"{Color.DIM}{Color.BRIGHT_WHITE}   — {q['author']}{Color.RESET}")
        print(f"{Color.DIM}{'─' * 80}{Color.RESET}")
        print()

    # ---------------------------------------------------------------
    # Module & DB path resolution
    # ---------------------------------------------------------------
    def get_module_path(self, module_name: str) -> Path:
        env_override = os.environ.get(f'ENTEROSCOPE_{module_name.upper()}_MODULE_PATH')
        if env_override:
            return Path(env_override)
        if hasattr(sys, 'prefix'):
            share_path = Path(sys.prefix) / "share" / "enteroscope" / "modules" / module_name
            if share_path.exists():
                return share_path
        return self.base_dir / "modules" / module_name

    def _find_script(self, module_name: str, candidates: List[str]) -> Optional[Path]:
        module_path = self.get_module_path(module_name)
        if not module_path.exists():
            return None
        for c in candidates:
            p = module_path / c
            if p.exists():
                return p
        # Fallback: first .py file that isn't a helper
        for p in sorted(module_path.glob("*.py")):
            if p.name.startswith('_') or p.name == '__init__.py':
                continue
            return p
        return None

    def _get_user_local_module(self, module_name: str) -> Path:
        return Path(os.environ.get(
            f"ENTEROSCOPE_{module_name.upper()}_MODULE_PATH",
            Path.home() / ".local" / "share" / "enteroscope" / module_name,
        ))

    # ---- MLST DB ---------------------------------------------------
    def get_mlst_db_dir(self, for_update: bool = False) -> Path:
        env_db = os.environ.get("ENTEROSCOPE_MLST_DB")
        if env_db:
            p = Path(env_db)
            if for_update:
                p.mkdir(parents=True, exist_ok=True)
                return p
            if (p / "pubmlst" / "ecloacae").exists() or (p / "pubmlst").exists():
                return p

        user_module = self._get_user_local_module("mlst_module")
        user_db = user_module / "db"
        if for_update:
            user_db.mkdir(parents=True, exist_ok=True)
            return user_db
        if (user_db / "pubmlst").exists():
            self.print_info(f"Using user-local MLST DB: {user_db}")
            return user_db

        packaged = self.get_module_path("mlst_module") / "db"
        if packaged.exists():
            return packaged

        self.print_warning("No populated MLST database found. Run `enteroscope --pull-mlst-db`.")
        user_db.mkdir(parents=True, exist_ok=True)
        return user_db

    # ---- MGE DB ----------------------------------------------------
    def get_mge_db_dir(self, for_update: bool = False) -> Path:
        env_db = os.environ.get("ENTEROSCOPE_MGE_DB")
        if env_db:
            p = Path(env_db)
            if for_update:
                p.mkdir(parents=True, exist_ok=True)
                return p
            return p

        user_module = self._get_user_local_module("mge_module")
        user_db = user_module / "mobileOG-db"
        if for_update:
            user_db.mkdir(parents=True, exist_ok=True)
            return user_db
        if user_db.exists() and any(user_db.iterdir()):
            self.print_info(f"Using user-local MGE DB: {user_db}")
            return user_db

        packaged = self.get_module_path("mge_module") / "mobileOG-db"
        if packaged.exists() and any(packaged.iterdir()):
            return packaged

        self.print_warning("No populated MGE database found. Run `enteroscope --pull-mge-db`.")
        user_db.mkdir(parents=True, exist_ok=True)
        return user_db

    # ---------------------------------------------------------------
    # File discovery
    # ---------------------------------------------------------------
    def _is_fasta(self, p: Path) -> bool:
        n = p.name.lower()
        return any(n.endswith(ext) for ext in
                   ('.fna', '.fasta', '.fna.gz', '.fasta.gz'))

    def find_fasta_files(self, input_path: str) -> List[Path]:
        self.print_info(f"Searching for FASTA files: {input_path}")
        if '*' in input_path or '?' in input_path:
            matched = glob.glob(input_path)
            files = [Path(f) for f in matched
                     if Path(f).is_file() and self._is_fasta(Path(f))
                     and not Path(f).name.startswith('.')]
            self.print_success(f"Found {len(files)} FASTA file(s)")
            return sorted(files)

        p = Path(input_path)
        if p.is_file() and self._is_fasta(p):
            self.print_success(f"Found single FASTA: {p.name}")
            return [p]

        if p.is_dir():
            files: List[Path] = []
            for ext in ('.fna', '.fasta', '.fna.gz', '.fasta.gz'):
                files.extend(glob.glob(str(p / f'*{ext}')))
            uniq = sorted({Path(f) for f in files if not Path(f).name.startswith('.')})
            if uniq:
                self.print_success(f"Found {len(uniq)} FASTA file(s) in directory")
            else:
                self.print_warning(f"No FASTA files found in: {input_path}")
            return uniq

        self.print_error(f"Input path not found: {input_path}")
        return []

    def get_file_pattern(self, fasta_files: List[Path]) -> str:
        if not fasta_files:
            return '"*.fna"'
        exts = set(f.suffix.lower() for f in fasta_files)
        if len(exts) == 1:
            return f'"*{list(exts)[0]}"'
        return '"*"'

    # ---------------------------------------------------------------
    # .gz decompression (one pass, shared temp dir)
    # ---------------------------------------------------------------
    def _prepare_fastas(self, fasta_files: List[Path]) -> List[Path]:
        """If any file is .gz, decompress once into a shared temp dir.
        Returns the list to pass to modules (decompressed where needed)."""
        gz = [f for f in fasta_files if f.name.endswith('.gz')]
        if not gz:
            return fasta_files

        decompress_dir = Path(self._register_temp(
            self._mkdtemp("enteroscope_decompress_")))
        self.print_info(f"Decompressing {len(gz)} gzipped FASTA file(s) → {decompress_dir}")
        prepared: List[Path] = []
        for f in fasta_files:
            if f.name.endswith('.gz'):
                target = decompress_dir / f.name[:-3]  # strip .gz
                with gzip.open(f, 'rb') as src, open(target, 'wb') as dst:
                    shutil.copyfileobj(src, dst)
                prepared.append(target)
            else:
                prepared.append(f)
        self.print_success(f"Prepared {len(prepared)} FASTA file(s) for module runs")
        return prepared

    # ---------------------------------------------------------------
    # Timed wrapper
    # ---------------------------------------------------------------
    def _run_timed(self, label: str, fn, *args, **kwargs):
        start = datetime.now()
        result = fn(*args, **kwargs)
        elapsed = (datetime.now() - start).total_seconds()
        self.module_times[label] = elapsed
        ts = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        if not self.quiet:
            print(f"{Color.DIM}[t]{Color.RESET} "
                  f"{Color.DIM}[{ts}]{Color.RESET} "
                  f"{label} finished in {Color.BRIGHT_WHITE}"
                  f"{str(datetime.now() - start).split('.')[0]}{Color.RESET}")
        if self.logger:
            self.logger.info(f"TIMING: {label} = {elapsed:.2f}s")
        return result

    def _log_subprocess(self, name: str, result):
        if result.stdout:
            self.logger.info(f"=== {name} STDOUT ===\n{result.stdout}")
        if result.stderr:
            self.logger.warning(f"=== {name} STDERR ===\n{result.stderr}")
        if result.returncode != 0 and not self.quiet:
            # Echo tail of stderr to console for actionable debugging
            print(f"\n{Color.BRIGHT_RED}── {name} FAILED "
                  f"(exit code {result.returncode}) ──{Color.RESET}")
            if result.stderr:
                tail = result.stderr.strip().splitlines()[-15:]
                print(f"{Color.RED}" + '\n'.join(tail) + f"{Color.RESET}")
            if result.stdout:
                tail = result.stdout.strip().splitlines()[-10:]
                print(f"{Color.DIM}" + '\n'.join(tail) + f"{Color.RESET}")
            print()

    # ---------------------------------------------------------------
    # Logging
    # ---------------------------------------------------------------
    def setup_logging(self, output_dir: Path):
        log_file = output_dir / "enteroscope_run.log"
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[logging.FileHandler(log_file, mode='w')],
        )
        self.logger = logging.getLogger("EnteroScope")
        self.logger.info(f"Logging to {log_file}")
        self.user_output_dir = output_dir

    # ---------------------------------------------------------------
    # Copy module results (batch files always, per-sample dirs only at full)
    # ---------------------------------------------------------------
    def _copy_module_results(self, src: Path, dst: Path) -> None:
        """Copy module outputs to dst — behaviour depends on report_level.

        full     : copy everything recursively, preserving structure. Used
                   only for debugging. Produces hundreds-to-thousands of
                   files including AMRFinder+ distribution artifacts,
                   per-sample HTMLs, and per-sample raw TSVs.

        summary  : copy only canonical summary files per SUMMARY_WHITELIST.
        final    : same as summary (final is a superset; the prune step
                   deletes module dirs after consolidation).

        Module name for whitelist lookup is dst.name (the output subdir
        name, e.g. 'amrfinder_results').
        """
        if not src.exists():
            return
        dst.mkdir(parents=True, exist_ok=True)

        # ---- Full: recursive with structure ----
        if self.report_level == 'full':
            copied_files = 0
            copied_dirs = 0
            for item in src.iterdir():
                if item.is_file():
                    shutil.copy2(item, dst / item.name)
                    copied_files += 1
                elif item.is_dir():
                    target = dst / item.name
                    if target.exists():
                        shutil.rmtree(target)
                    shutil.copytree(item, target)
                    copied_dirs += 1
            if self.logger:
                self.logger.info(
                    f"Copied {copied_files} file(s), {copied_dirs} dir(s) "
                    f"from {src.name} → {dst.name} (full)"
                )
            return

        # ---- summary / final: whitelist only ----
        import fnmatch
        mod_name = dst.name
        patterns = SUMMARY_WHITELIST.get(mod_name, [])

        if not patterns:
            # Unknown module — fall back to top-level files only
            copied = 0
            for item in src.iterdir():
                if item.is_file():
                    shutil.copy2(item, dst / item.name)
                    copied += 1
            if self.logger:
                self.logger.info(
                    f"Copied {copied} file(s) from {src.name} → {dst.name} "
                    f"(no whitelist; top-level only)"
                )
            return

        copied = 0
        kept_names = []
        for item in src.rglob('*'):
            if not item.is_file():
                continue
            if any(fnmatch.fnmatch(item.name, pat) for pat in patterns):
                shutil.copy2(item, dst / item.name)
                copied += 1
                kept_names.append(item.name)

        if self.logger:
            self.logger.info(
                f"Copied {copied} summary file(s) from {src.name} → {dst.name}"
            )
            if kept_names and copied <= 20:
                self.logger.info(f"  Kept: {', '.join(sorted(set(kept_names)))}")

    # ---------------------------------------------------------------
    # Core module runner
    # ---------------------------------------------------------------
    def run_module_in_temp(self, module_name: str, fasta_files: List[Path],
                           cmd_builder, output_subdir_name: Optional[str] = None,
                           ignore_patterns: Optional[List[str]] = None,
                           collect_from: Optional[Path] = None,
                           extra_resources: Optional[List[Tuple[Path, str]]] = None) -> bool:
        """
        Run a module inside an isolated temp directory.

        Parameters
        ----------
        module_name        : directory under modules/
        fasta_files        : prepared (decompressed) FASTA paths
        cmd_builder        : callable(module_temp_dir, pattern_str) -> str | list
                             Returns the command to run with cwd=module_temp_dir.
        output_subdir_name : subdir under user_output_dir for results
                             (defaults via self.module_output_map)
        ignore_patterns    : optional ignore list for shutil.copytree
        collect_from       : subdir *within* module_temp where outputs live
                             (default: module_temp root)
        extra_resources    : optional list of (src_dir, rel_dst) — additional
                             directories copied into module_temp after the
                             module tree is copied. Used by run_mge to inject
                             the resolved mobileOG-db from either the module
                             dir (writable env) or ~/.local/share (read-only).
        """
        module_orig = self.get_module_path(module_name)
        if not module_orig.exists():
            self.print_error(f"Module not found: {module_orig}")
            return False

        temp_dir = Path(self._register_temp(
            self._mkdtemp(f"enteroscope_{module_name}_")))
        module_temp = temp_dir / module_name

        try:
            ignore = shutil.ignore_patterns(*(ignore_patterns or [
                '__pycache__', '*.pyc', '*.fna', '*.fasta',
                'results', '*_results',
            ]))
            shutil.copytree(module_orig, module_temp, dirs_exist_ok=True, ignore=ignore)

            # Copy extra resources (e.g., MGE DB from user-local path)
            if extra_resources:
                for src_dir, rel_dst in extra_resources:
                    src_path = Path(src_dir)
                    if not src_path.exists():
                        if self.logger:
                            self.logger.warning(
                                f"extra_resource missing: {src_path}"
                            )
                        continue
                    target = module_temp / rel_dst
                    target.parent.mkdir(parents=True, exist_ok=True)
                    if target.exists():
                        shutil.rmtree(target)
                    shutil.copytree(src_path, target)
                    if self.logger:
                        self.logger.info(
                            f"Copied extra resource: {src_path.name} → {rel_dst}"
                        )

            for f in fasta_files:
                shutil.copy2(f, module_temp / f.name)

            pattern = self.get_file_pattern(fasta_files)
            self.print_info(f"Copied {len(fasta_files)} FASTA(s) to {module_name}")
            self.print_info(f"Running {module_name} with pattern {pattern}")

            cmd = cmd_builder(module_temp, pattern)
            self.logger.info(f"$ cwd={module_temp} cmd={cmd}")

            result = subprocess.run(
                cmd, shell=isinstance(cmd, str),
                cwd=module_temp, capture_output=True, text=True,
            )
            self._log_subprocess(module_name, result)
            if result.returncode != 0:
                self.print_error(f"{module_name} exited {result.returncode}")
                return False

            src = (module_temp / collect_from) if collect_from else module_temp
            if not src.exists():
                self.print_error(f"{module_name}: expected output dir missing: {src}")
                return False

            out_name = output_subdir_name or self.module_output_map.get(
                module_name, f"{module_name}_results")
            dst = self.user_output_dir / out_name
            self._copy_module_results(src, dst)
            self.print_success(f"{module_name} → {out_name}")
            return True

        except Exception as e:
            self.print_error(f"{module_name} exception: {e}")
            self.logger.error(traceback.format_exc())
            return False
        finally:
            if not self.keep_temp:
                shutil.rmtree(temp_dir, ignore_errors=True)

    # ---------------------------------------------------------------
    # Individual module runners
    # ---------------------------------------------------------------
    def run_fasta_qc(self, fasta_files, output_dir, threads) -> bool:
        script = self._find_script(
            "qc_module",
            ["enteroscope_fasta_qc.py", "fasta_qc.py",
             "staph_fasta_qc.py", "enteroscope_qc.py"],
        )
        if not script:
            self.print_error("qc_module script not found")
            return False

        def build(module_temp, pattern):
            return (f"{sys.executable} {script.name} {pattern} "
                    f"-o {DIR_FASTA_QC} -c {threads}")

        return self.run_module_in_temp(
            "qc_module", fasta_files, build,
            collect_from=DIR_FASTA_QC,
            ignore_patterns=['__pycache__', '*.pyc', DIR_FASTA_QC],
        )

    def run_mlst(self, fasta_files, output_dir, threads) -> bool:
        script = self._find_script("mlst_module", ["mlst_module.py"])
        if not script:
            self.print_error("mlst_module script not found")
            return False
        db_dir = self.get_mlst_db_dir()

        def build(module_temp, pattern):
            # Use a LIST (shell=False) so the glob arrives verbatim at
            # argparse. The shell would otherwise expand "*.fna" into
            # two positional args, which breaks argparse (argparse sees
            # the first file as -i, the second as an unknown positional).
            # The module's own find_fasta_files() will glob inside
            # module_temp where the samples were copied.
            return [
                sys.executable, script.name,
                "-i", pattern.strip('"'),
                "-o", DIR_MLST,
                "-db", str(db_dir),
                "-sc", "bin",
                "--batch",
            ]

        return self.run_module_in_temp(
            "mlst_module", fasta_files, build,
            collect_from=DIR_MLST,
            ignore_patterns=[
                '__pycache__', '*.pyc', DIR_MLST,
            ],
        )

    def run_hsp60(self, fasta_files, output_dir, threads) -> bool:
        script = self._find_script(
            "hsp60_module",
            ["hsp60_module.py", "hsp60_typing.py", "enteroscope_hsp60.py"],
        )
        if not script:
            self.print_error("hsp60_module script not found")
            return False

        def build(module_temp, pattern):
            # hsp60_module.py does NOT do internal globbing like
            # mlst_module.py does. Passing "*.fna" makes it treat that
            # pattern as a literal path → "No sequence files found for
            # input: *.fna".
            #
            # Passing the module_temp directory path makes hsp60 scan
            # that dir for FASTA files — and module_temp is where
            # run_module_in_temp() just copied the samples.
            #
            # hsp60 argparse verified: -i INPUT -o OUTPUT_DIR [-t THREADS]
            # (no --batch flag; -t not --threads).
            return [
                sys.executable, script.name,
                "-i", str(module_temp),
                "-o", DIR_HSP60,
                "-t", str(threads),
            ]

        result = self.run_module_in_temp(
            "hsp60_module", fasta_files, build,
            collect_from=DIR_HSP60,
            ignore_patterns=[
                '__pycache__', '*.pyc', DIR_HSP60,
            ],
        )

        # Catch silent "0 samples" exits — hsp60 returns 0 even when
        # nothing was processed, so we must verify output was produced.
        if result:
            out_dir = output_dir / DIR_HSP60
            files = list(out_dir.glob("*")) if out_dir.exists() else []
            if not files:
                self.print_warning(
                    "hsp60_module finished but produced NO output files. "
                    "The -i <dir> approach may need adjusting for this "
                    "version of hsp60_module. Run with --keep-temp and "
                    "inspect:  ls <tmp>/enteroscope_hsp60_module_*/hsp60_module/"
                )

        return result

    def run_amrfinder(self, fasta_files, output_dir, threads,
                      min_identity=None, min_coverage=None,
                      skip_mutations=False, force_update=False) -> bool:
        script = self._find_script(
            "amr_module",
            ["enteroscope_amrfinder.py", "amrfinder_standalone.py"],
        )
        if not script:
            self.print_error("amr_module script not found")
            return False
        if force_update:
            self.update_amr_database(force=True)

        def build(module_temp, pattern):
            cmd = f"{sys.executable} {script.name} {pattern}"
            if min_identity is not None:
                cmd += f" --min-identity {min_identity}"
            if min_coverage is not None:
                cmd += f" --min-coverage {min_coverage}"
            if skip_mutations:
                cmd += " --skip-mutations"
            return cmd

        return self.run_module_in_temp(
            "amr_module", fasta_files, build,
            ignore_patterns=['__pycache__', '*.pyc', '*.fna', '*.fasta',
                             'amrfinder_results', DIR_AMR],
        )

    def run_abricate(self, fasta_files, output_dir, threads,
                     min_identity=80, min_coverage=80) -> bool:
        script = self._find_script(
            "abricate_module",
            ["enteroscope_abricate.py", "abricate_standalone.py"],
        )
        if not script:
            self.print_error("abricate_module script not found")
            return False

        def build(module_temp, pattern):
            return (f"{sys.executable} {script.name} {pattern} "
                    f"--minid {min_identity} --mincov {min_coverage}")

        return self.run_module_in_temp(
            "abricate_module", fasta_files, build,
            ignore_patterns=['__pycache__', '*.pyc', '*.fna', '*.fasta',
                             'abricate_results', DIR_ABRICATE],
        )

    def run_mge(self, fasta_files, output_dir, threads) -> bool:
        script = self._find_script(
            "mge_module",
            ["MGEFinder.py", "enteroscope_mge.py"],
        )
        if not script:
            self.print_error("mge_module script not found")
            return False

        db_dir = self.get_mge_db_dir()
        db_leaf = self._resolve_mge_db_leaf(db_dir)

        # Extract the beatrix folder name (e.g. "beatrix-1-6_v1_all")
        beatrix_name = db_leaf.split("/")[-1]
        beatrix_src = db_dir / beatrix_name

        extra_resources = []
        if beatrix_src.exists():
            # Source the DB explicitly from wherever get_mge_db_dir() found it.
            # Works whether that's the module dir (writable) or
            # ~/.local/share/enteroscope/mge_module (read-only).
            extra_resources.append((beatrix_src, db_leaf))
        else:
            self.print_warning(
                f"mobileOG-db not found at {beatrix_src}. "
                "Run `enteroscope --pull-mge-db` first."
            )

        def build(module_temp, pattern):
            pat = pattern.strip('"')
            return (f"{sys.executable} {script.name} -i {pat} "
                    f"-d {DIR_MGE} -db_dir {db_leaf}")

        return self.run_module_in_temp(
            "mge_module", fasta_files, build,
            collect_from=DIR_MGE,
            ignore_patterns=['__pycache__', '*.pyc', '*.fna', '*.fasta',
                             DIR_MGE, 'annotations', 'test_hits.tsv',
                             'mobileOG-db'],  # skip packaged DB — inject our own
            extra_resources=extra_resources,
        )

    def _resolve_mge_db_leaf(self, db_dir: Path) -> str:
        """mobileOG-db's active subdirectory (e.g. beatrix-1-6_v1_all)."""
        env_leaf = os.environ.get("ENTEROSCOPE_MGE_DB_LEAF")
        if env_leaf:
            return env_leaf
        # Try common subdir names
        for candidate in ("beatrix-1-6_v1_all", "beatrix-1-5_v1_all"):
            if (db_dir / candidate).exists():
                return f"mobileOG-db/{candidate}"
        # Fall back to whatever subdir is present
        for p in db_dir.iterdir() if db_dir.exists() else []:
            if p.is_dir():
                return f"mobileOG-db/{p.name}"
        return "mobileOG-db/beatrix-1-6_v1_all"

    # ---------------------------------------------------------------
    # Parallel typing group: qc + mlst + hsp60
    # ---------------------------------------------------------------
    def run_typing_in_parallel(self, fasta_files, output_dir, threads) -> Dict[str, bool]:
        per_mod_threads = max(1, threads // 3)
        self.display_module_header(
            "Parallel typing group",
            f"QC(fastANI) + MLST + hsp60 → {per_mod_threads} threads each",
        )
        tasks = [
            ("QC", self.run_fasta_qc, (fasta_files, output_dir, per_mod_threads)),
            ("MLST", self.run_mlst, (fasta_files, output_dir, per_mod_threads)),
            ("hsp60", self.run_hsp60, (fasta_files, output_dir, per_mod_threads)),
        ]
        results: Dict[str, bool] = {}
        with ThreadPoolExecutor(max_workers=3) as pool:
            futures = {}
            for name, fn, args in tasks:
                futures[pool.submit(self._run_timed, name, fn, *args)] = name
            for future in as_completed(futures):
                name = futures[future]
                try:
                    results[name] = future.result()
                except Exception as e:
                    self.print_error(f"{name} raised: {e}")
                    results[name] = False
        print()
        return results

    # ---------------------------------------------------------------
    # Reporting modules
    # ---------------------------------------------------------------
    def _find_in_module_dir(self, output_dir: Path, module_dir_name: str,
                            filename: str) -> Optional[Path]:
        """Return file inside module_dir (flat or nested), else None."""
        mod_dir = output_dir / module_dir_name
        for candidate in (mod_dir / filename,
                          mod_dir / module_dir_name / filename):
            if candidate.exists():
                return candidate
        return None

    def _stage_reporter_inputs(self, output_dir: Path, module_temp: Path):
        """Copy only canonical summary TSVs + HTMLs into module_temp.

        Explicit dict (REPORTER_SUMMARY_TSVS / REPORTER_SUMMARY_HTMLS) instead
        of globbing — so per-sample HTMLs and AMRFinderPlus DB TSVs never
        sneak in and confuse the gene-centric reporter's discover().

        Returns (staged_count, missing_list).
        """
        staged = 0
        missing = []

        for mod_dir_name, filename in REPORTER_SUMMARY_TSVS:
            src = self._find_in_module_dir(output_dir, mod_dir_name, filename)
            if src:
                try:
                    shutil.copy2(src, module_temp / filename)
                    staged += 1
                except Exception as e:
                    self.logger.warning(f"Could not copy {src}: {e}")
            else:
                missing.append(f'{mod_dir_name}/{filename}')

        for mod_dir_name, filename in REPORTER_SUMMARY_HTMLS:
            src = self._find_in_module_dir(output_dir, mod_dir_name, filename)
            if src:
                try:
                    shutil.copy2(src, module_temp / filename)
                    staged += 1
                except Exception as e:
                    self.logger.warning(f"Could not copy {src}: {e}")
            else:
                missing.append(f'{mod_dir_name}/{filename}')

        self.print_info(f'Staged {staged} summary file(s) for reporters')
        if missing:
            self.logger.info(
                f'Missing summary file(s) (expected when a module is skipped): '
                f'{", ".join(missing)}'
            )
        return staged, missing

    def run_gene_centric_reports(self, output_dir: Path) -> bool:
        """Run comprehensive + ultimate gene-centric reporters in gene_centric_module."""
        module_name = "gene_centric_module"
        module_orig = self.get_module_path(module_name)
        if not module_orig.exists():
            self.print_error(f"{module_name} not found: {module_orig}")
            return False

        temp_dir = Path(self._register_temp(
            self._mkdtemp("enteroscope_gene_centric_")))
        module_temp = temp_dir / module_name

        try:
            shutil.copytree(
                module_orig, module_temp, dirs_exist_ok=True,
                ignore=shutil.ignore_patterns(
                    'ULTIMATE_GENE_CENTRIC_REPORTS',
                    'ENTEROSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS',
                    '__pycache__', '*.pyc',
                ),
            )

            # Stage ONLY canonical summary TSVs + HTMLs.
            # No globbing → per-sample HTMLs never sneak in.
            self._stage_reporter_inputs(output_dir, module_temp)

            # ---- Stage 1: comprehensive reporter (needs TSVs) ----
            comp_script = module_temp / "enteroscope_comprehensive_reporter.py"
            if not comp_script.exists():
                alt = (self.get_module_path("sample_centric_module")
                       / "enteroscope_comprehensive_reporter.py")
                if alt.exists():
                    shutil.copy2(alt, comp_script)

            if comp_script.exists():
                self.print_info("Running comprehensive reporter...")
                result = subprocess.run(
                    [sys.executable, comp_script.name, "--dir", "."],
                    cwd=module_temp, capture_output=True, text=True,
                )
                self._log_subprocess("comprehensive", result)
                if result.returncode == 0:
                    found = 0
                    for ext in ('.html', '.json', '.tsv'):
                        src = module_temp / f"enteroscope_comprehensive_report{ext}"
                        if src.exists():
                            shutil.copy2(src, output_dir / src.name)
                            self.print_info(
                                f"  ✓ enteroscope_comprehensive_report{ext}"
                            )
                            found += 1
                    if found:
                        self.print_success(
                            f"Comprehensive report generated ({found}/3 files)"
                        )
                    else:
                        self.print_warning(
                            "Comprehensive reporter exited 0 but produced "
                            "no enteroscope_comprehensive_report.* files"
                        )
                else:
                    self.print_warning(
                        "Comprehensive reporter failed — continuing"
                    )

            # ---- Stage 2: ultimate gene-centric reporter (needs HTMLs) ----
            gc_script = module_temp / "enteroscope_gene_centric_reporter.py"
            if not gc_script.exists():
                self.print_error(
                    "enteroscope_gene_centric_reporter.py not found"
                )
                return False

            self.print_info("Running ultimate gene-centric reporter...")
            result = subprocess.run(
                [sys.executable, gc_script.name, "-i", ".",
                 "-o", DIR_GENE_CENTRIC],
                cwd=module_temp, capture_output=True, text=True,
            )
            self._log_subprocess("gene-centric reporter", result)
            if result.returncode != 0:
                self.print_error(
                    f"Gene-centric reporter failed ({result.returncode})"
                )
                return False

            src_dir = module_temp / DIR_GENE_CENTRIC
            if not src_dir.exists():
                self.print_error(f"{DIR_GENE_CENTRIC} not produced")
                return False

            dst_dir = output_dir / DIR_GENE_CENTRIC
            if dst_dir.exists():
                shutil.rmtree(dst_dir)
            shutil.copytree(src_dir, dst_dir)
            self.print_success(f"Gene-centric reports → {DIR_GENE_CENTRIC}")
            return True

        except Exception as e:
            self.print_error(f"Gene-centric reporter exception: {e}")
            self.logger.error(traceback.format_exc())
            return False
        finally:
            if not self.keep_temp:
                shutil.rmtree(temp_dir, ignore_errors=True)

    def run_sample_centric_report(self, output_dir: Path) -> bool:
        module_name = "sample_centric_module"
        module_orig = self.get_module_path(module_name)
        if not module_orig.exists():
            self.print_error(f"{module_name} not found: {module_orig}")
            return False

        temp_dir = Path(self._register_temp(
            self._mkdtemp("enteroscope_sample_centric_")))
        module_temp = temp_dir / module_name

        try:
            shutil.copytree(
                module_orig, module_temp, dirs_exist_ok=True,
                ignore=shutil.ignore_patterns(
                    'ULTIMATE_SAMPLE_CENTRIC_REPORTS',
                    'ENTEROSCOPE_ULTIMATE_SAMPLE_CENTRIC_REPORTS',
                    '__pycache__', '*.pyc',
                ),
            )

            # Same dict-staged summary files as gene-centric.
            self._stage_reporter_inputs(output_dir, module_temp)

            sc_script = self._find_script(
                module_name,
                ["enteroscope_sample_centric_reporter.py",
                 "ultimate_samplecentric_reporter.py"],
            )
            if not sc_script:
                self.print_error("sample-centric reporter script not found")
                return False

            self.print_info("Running sample-centric reporter...")
            result = subprocess.run(
                [sys.executable, sc_script.name, "-i", ".",
                 "-o", DIR_SAMPLE_CENTRIC],
                cwd=module_temp, capture_output=True, text=True,
            )
            self._log_subprocess("sample-centric reporter", result)
            if result.returncode != 0:
                self.print_error(f"Sample-centric reporter failed ({result.returncode})")
                return False

            src_dir = module_temp / DIR_SAMPLE_CENTRIC
            if not src_dir.exists():
                self.print_error(f"{DIR_SAMPLE_CENTRIC} not produced")
                return False

            dst_dir = output_dir / DIR_SAMPLE_CENTRIC
            if dst_dir.exists():
                shutil.rmtree(dst_dir)
            shutil.copytree(src_dir, dst_dir)
            self.print_success(f"Sample-centric reports → {DIR_SAMPLE_CENTRIC}")
            return True

        except Exception as e:
            self.print_error(f"Sample-centric reporter exception: {e}")
            self.logger.error(traceback.format_exc())
            return False
        finally:
            if not self.keep_temp:
                shutil.rmtree(temp_dir, ignore_errors=True)

    # ---------------------------------------------------------------
    # Final report consolidation
    # ---------------------------------------------------------------
    def copy_to_final_report(self, output_dir: Path):
        self.print_info("Consolidating results into EnteroScope_final_report/...")
        final_dir = output_dir / DIR_FINAL
        final_dir.mkdir(parents=True, exist_ok=True)

        # Comprehensive reports
        for ext in ('.html', '.json', '.tsv'):
            src = output_dir / f"enteroscope_comprehensive_report{ext}"
            if src.exists():
                shutil.copy2(src, final_dir / src.name)
                self.print_info(f"  ✓ {src.name}")

        # Ultimate gene-centric reports
        gc_dir = output_dir / DIR_GENE_CENTRIC
        if gc_dir.exists():
            target = final_dir / DIR_GENE_CENTRIC
            if target.exists():
                shutil.rmtree(target)
            shutil.copytree(gc_dir, target)
            self.print_info(f"  ✓ {DIR_GENE_CENTRIC}/")
            shutil.rmtree(gc_dir, ignore_errors=True)

        # Ultimate sample-centric reports
        sc_dir = output_dir / DIR_SAMPLE_CENTRIC
        if sc_dir.exists():
            target = final_dir / DIR_SAMPLE_CENTRIC
            if target.exists():
                shutil.rmtree(target)
            shutil.copytree(sc_dir, target)
            self.print_info(f"  ✓ {DIR_SAMPLE_CENTRIC}/")
            shutil.rmtree(sc_dir, ignore_errors=True)

        # Remove comprehensive duplicates at root (already copied into final_dir)
        for ext in ('.html', '.json', '.tsv'):
            dup = output_dir / f"enteroscope_comprehensive_report{ext}"
            if dup.exists():
                dup.unlink()

        self.print_success(f"All results consolidated → {final_dir}")

    def _prune_by_report_level(self, output_dir: Path):
        if self.report_level == 'full':
            self.print_info("Report level: full (all intermediate files kept)")
            return
        final_dir = output_dir / DIR_FINAL
        if not final_dir.exists() or not any(final_dir.iterdir()):
            self.print_warning("Final report dir missing/empty — skipping prune")
            return

        if self.report_level == 'final':
            removed = 0
            for name in ALL_MODULE_DIRS:
                d = output_dir / name
                if d.exists():
                    shutil.rmtree(d, ignore_errors=True)
                    removed += 1
            self.print_success(f"Report level: final — removed {removed} module dir(s)")
            return

        # report_level == 'summary' — only remove per-sample subdirs if any remained
        removed_dirs = 0
        for name in ALL_MODULE_DIRS:
            d = output_dir / name
            if not d.exists():
                continue
            for item in list(d.iterdir()):
                if item.is_dir():
                    shutil.rmtree(item, ignore_errors=True)
                    removed_dirs += 1
        if removed_dirs:
            self.print_success(
                f"Report level: summary — removed {removed_dirs} residual per-sample folder(s)")
        else:
            self.print_success("Report level: summary — only batch files retained")

    # ---------------------------------------------------------------
    # DB management
    # ---------------------------------------------------------------
    def update_amr_database(self, force: bool = False) -> bool:
        amr_path = self.get_module_path("amr_module")
        script = self._find_script("amr_module",
                                    ["enteroscope_amrfinder.py", "amrfinder_standalone.py"])
        if not script:
            self.print_error("AMR script not found — cannot manage DB")
            return False
        if self.logger is None:
            logging.basicConfig(level=logging.INFO, format='%(message)s')
            self.logger = logging.getLogger("EnteroScope")

        self.print_info("Updating AMRFinderPlus database...")
        flag = "--force-update" if force else "--update-db"
        result = subprocess.run(
            [sys.executable, str(script), flag],
            cwd=amr_path, capture_output=True, text=True,
        )
        self._log_subprocess("AMR DB update", result)
        if result.returncode == 0:
            self.print_success("AMR database updated")
            return True
        self.print_error("AMR database update failed")
        return False

    def pull_mlst_database(self) -> bool:
        """Download pre-built E. cloacae complex MLST database."""
        module_path = self.get_module_path("mlst_module")
        if os.access(module_path, os.W_OK):
            target = module_path
            self.print_info(f"Writing MLST DB into writable module dir: {target}")
        else:
            target = self._get_user_local_module("mlst_module")
            target.mkdir(parents=True, exist_ok=True)
            self.print_info(f"System module read-only; using user-local: {target}")

        repo_url = os.environ.get(
            "ENTEROSCOPE_MLST_REPO_URL",
            "https://github.com/bbeckley-hub/mlst/archive/refs/heads/master.zip",
        )
        zip_file = Path(tempfile.mktemp(suffix=".zip"))
        extract_dir = None
        try:
            self.print_info("Downloading MLST data from GitHub...")
            urllib.request.urlretrieve(repo_url, zip_file)
            extract_dir = Path(self._register_temp(
                self._mkdtemp("enteroscope_mlst_extract_")))

            with zipfile.ZipFile(zip_file, 'r') as z:
                z.extractall(extract_dir)

            src_root = next(extract_dir.iterdir(), None)
            if not src_root or not src_root.is_dir():
                self.print_error("Could not find extracted repo root")
                return False

            for dirname in ('bin', 'db', 'perl5', 'scripts'):
                src = src_root / dirname
                if src.exists():
                    dst = target / dirname
                    if dst.exists():
                        shutil.rmtree(dst)
                    shutil.copytree(src, dst)
                    self.print_info(f"  ✓ {dirname}/")

            # Verify E. cloacae scheme (ecloacae in PubMLST)
            db_check = target / "db" / "pubmlst" / "ecloacae"
            if not db_check.exists():
                self.print_warning(
                    f"Expected ecloacae scheme at {db_check} not found. "
                    f"Available schemes: "
                    + ", ".join(p.name for p in (target / 'db' / 'pubmlst').iterdir()
                                if p.is_dir()) if (target / 'db' / 'pubmlst').exists()
                    else "N/A"
                )

            self.print_success(f"MLST module → {target}")
            os.environ['ENTEROSCOPE_MLST_MODULE_PATH'] = str(target)
            os.environ['ENTEROSCOPE_MLST_DB'] = str(target / "db")
            return True
        except Exception as e:
            self.print_error(f"MLST pull failed: {e}")
            return False
        finally:
            zip_file.unlink(missing_ok=True)
            if extract_dir:
                shutil.rmtree(extract_dir, ignore_errors=True)

    def update_mlst_database(self) -> bool:
        """Refresh E. cloacae complex MLST scheme from PubMLST (API key required)."""
        module_path = self.get_module_path("mlst_module")
        if os.access(module_path, os.W_OK):
            target_module = module_path
        else:
            target_module = self._get_user_local_module("mlst_module")

        db_dir = target_module / "db"
        script_dir = target_module / "bin"

        if not db_dir.exists():
            self.print_error(f"MLST DB dir not found at {db_dir}")
            self.print_info("Run `enteroscope --pull-mlst-db` first.")
            return False
        if not script_dir.exists():
            self.print_error(f"MLST bin/ not found at {script_dir}")
            return False

        os.environ['ENTEROSCOPE_MLST_MODULE_PATH'] = str(target_module)
        os.environ['ENTEROSCOPE_MLST_DB'] = str(db_dir)

        try:
            sys.path.insert(0, str(module_path))
            from mlst_module import update_mlst_database as _update
        except ImportError as e:
            self.print_error(f"Could not import mlst_module: {e}")
            return False

        self.print_info(f"Updating MLST from PubMLST → {db_dir}")
        return _update(db_dir, script_dir)

    @staticmethod
    def _mge_db_has_data(db_dir: Optional[Path]) -> bool:
        """Return True if the directory contains the beatrix DIAMOND index."""
        if db_dir is None or not db_dir.exists():
            return False
        candidates = [
            db_dir / "beatrix-1-6_v1_all" / "mobileOG-db-beatrix-1.6.dmnd",
            db_dir / "mobileOG-db-beatrix-1.6.dmnd",
            db_dir / "beatrix-1-6_v1_all.dmnd",
        ]
        return any(c.exists() for c in candidates)
    def pull_mge_database(self) -> bool:
        """Download the mobileOG-db payload from the GitHub release.

        Docker/Singularity users do not need this — the data is baked
        into the image and get_mge_db_dir() finds it there automatically.
        Conda/source users run `enteroscope --pull-mge-db` once after
        install.

        Downloads a version-pinned release asset:
            https://github.com/bbeckley-hub/enteroscope/releases/download/
                v{__version__}/enteroscope-mge-data-v{__version__}.zip
        Override with $ENTEROSCOPE_MGE_PULL_URL.
        """
        # ---- Skip download if DB already present ----
        module_path = self.get_module_path("mge_module")
        candidates = [module_path / "mobileOG-db",
                      self._get_user_local_module("mge_module") / "mobileOG-db"]
        for db_path in candidates:
            if self._mge_db_has_data(db_path):
                self.print_info(f"MGE database already present: {db_path}")
                self.print_info(
                    "No download needed. Remove the folder above to force "
                    "redownload."
                )
                return True

        # ---- Determine target root ----
        if module_path.exists() and os.access(module_path, os.W_OK):
            target_root = module_path
            self.print_info(f"Using writable module directory: {target_root}")
        else:
            target_root = self._get_user_local_module("mge_module")
            target_root.mkdir(parents=True, exist_ok=True)
            self.print_info(
                f"Module dir is read-only; using user-local path: {target_root}"
            )

        # ---- Version-pinned GitHub release asset URL ----
        repo_url = os.environ.get(
            "ENTEROSCOPE_MGE_PULL_URL",
            f"https://github.com/bbeckley-hub/enteroscope/releases/download/"
            f"v{__version__}/enteroscope-mge-data-v{__version__}.zip",
        )
        temp_zip = Path(tempfile.mktemp(suffix=".zip"))
        extract_dir = None

        try:
            self.print_info(f"Downloading mobileOG-db from {repo_url}")
            self.print_info(
                "Payload is approximately 300 MB, may take a few minutes..."
            )
            urllib.request.urlretrieve(repo_url, temp_zip)
            self.print_success("Download complete")

            extract_dir = Path(self._register_temp(
                self._mkdtemp("enteroscope_mge_extract_")))
            with zipfile.ZipFile(temp_zip, "r") as zip_ref:
                zip_ref.extractall(extract_dir)
            if self.logger:
                self.logger.info(f"Extracted to {extract_dir}")

            # ---- Find beatrix-1-6_v1_all in the archive ----
            beatrix_dir = None
            for root, dirs, _ in os.walk(extract_dir):
                if "beatrix-1-6_v1_all" in dirs:
                    beatrix_dir = Path(root) / "beatrix-1-6_v1_all"
                    break

            if beatrix_dir is None:
                self.print_error(
                    "Could not find 'beatrix-1-6_v1_all' directory in "
                    "downloaded zip. Check the release asset contains "
                    "mobileOG-db/beatrix-1-6_v1_all/."
                )
                return False

            dmnd = beatrix_dir / "mobileOG-db-beatrix-1.6.dmnd"
            if not dmnd.exists():
                self.print_error(
                    f"DIAMOND index missing from archive: {dmnd.name}"
                )
                return False

            # ---- Copy into target ----
            target_beatrix = target_root / "mobileOG-db" / "beatrix-1-6_v1_all"
            if target_beatrix.exists():
                shutil.rmtree(target_beatrix)
            target_beatrix.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(beatrix_dir, target_beatrix)

            # ---- Verify install ----
            dmnd_target = target_beatrix / "mobileOG-db-beatrix-1.6.dmnd"
            if not dmnd_target.exists():
                self.print_error(
                    f"Install verification failed: {dmnd_target} not present"
                )
                return False

            size_mb = dmnd_target.stat().st_size / (1024 * 1024)
            self.print_success(
                f"mobileOG-db installed to {target_root / 'mobileOG-db'} "
                f"(DIAMOND index: {size_mb:.0f} MB)"
            )

            os.environ["ENTEROSCOPE_MGE_DB"] = str(target_root / "mobileOG-db")
            os.environ["ENTEROSCOPE_MGE_MODULE_PATH"] = str(target_root)
            return True

        except Exception as e:
            self.print_error(f"Failed to download/extract mobileOG-db: {e}")
            if self.logger:
                self.logger.error(traceback.format_exc())
            return False
        finally:
            if temp_zip.exists():
                temp_zip.unlink()
            if extract_dir and extract_dir.exists():
                shutil.rmtree(extract_dir, ignore_errors=True)

    # ---------------------------------------------------------------
    # Full pipeline
    # ---------------------------------------------------------------
    def run_complete_analysis(
        self,
        input_path: str,
        output_dir: str,
        threads: int = 2,
        skip_modules: Optional[Dict[str, bool]] = None,
        skip_gene_centric: bool = False,
        skip_sample_centric: bool = False,
        skip_comprehensive: bool = False,
        amr_min_identity: Optional[float] = None,
        amr_min_coverage: Optional[float] = None,
        amr_skip_mutations: bool = False,
        amr_force_update: bool = False,
        abricate_min_identity: int = 80,
        abricate_min_coverage: int = 80,
        clean_output: bool = False,
        report_level: str = 'summary',
    ):
        if skip_modules is None:
            skip_modules = {}

        self.report_level = report_level
        start_time = datetime.now()

        try:
            self.print_banner()
            self.display_daily_quote()

            out_path = Path(output_dir)
            if clean_output and out_path.exists():
                self.print_info(f"Cleaning previous output: {out_path}")
                shutil.rmtree(out_path)
            out_path.mkdir(parents=True, exist_ok=True)
            self.setup_logging(out_path)

            fasta_files = self.find_fasta_files(input_path)
            if not fasta_files:
                self.print_error("No FASTA files found — aborting")
                return

            # Decompress .gz once
            fasta_files = self._prepare_fastas(fasta_files)

            exts = set(f.suffix.lower() for f in fasta_files)
            self.print_success(f"Analyzing {len(fasta_files)} sample(s) "
                               f"[{', '.join(exts)}]")
            self.print_info(f"Report level: {report_level}")

            # Create module dirs
            for name in ALL_MODULE_DIRS:
                (out_path / name).mkdir(exist_ok=True)

            # ---- Analysis -------------------------------------------
            results: Dict[str, bool] = {}

            # Group 1: parallel (QC/mlst/hsp60)
            if not all(skip_modules.get(k, False)
                       for k in ('fasta_qc', 'mlst', 'hsp60')):
                # Filter which ones to run
                tasks_to_skip = skip_modules
                # Use parallel function; skipped modules are simply not submitted
                per_mod_threads = max(1, threads // 3)
                self.display_module_header(
                    "Parallel typing group (QC + MLST + hsp60)",
                    f"{per_mod_threads} threads each",
                )
                with ThreadPoolExecutor(max_workers=3) as pool:
                    futures = {}
                    if not tasks_to_skip.get('fasta_qc', False):
                        futures[pool.submit(
                            self._run_timed, "QC",
                            self.run_fasta_qc, fasta_files, out_path, per_mod_threads)
                        ] = "QC"
                    if not tasks_to_skip.get('mlst', False):
                        futures[pool.submit(
                            self._run_timed, "MLST",
                            self.run_mlst, fasta_files, out_path, per_mod_threads)
                        ] = "MLST"
                    if not tasks_to_skip.get('hsp60', False):
                        futures[pool.submit(
                            self._run_timed, "hsp60",
                            self.run_hsp60, fasta_files, out_path, per_mod_threads)
                        ] = "hsp60"
                    for future in as_completed(futures):
                        name = futures[future]
                        try:
                            results[name] = future.result()
                        except Exception as e:
                            self.print_error(f"{name}: {e}")
                            results[name] = False
                print()

            # Group 2: sequential (AMR / ABRicate / MGE)
            if not skip_modules.get('amr', False):
                self.display_module_header(
                    "AMR analysis", self.module_subtitles['AMR'])
                results['AMR'] = self._run_timed(
                    "AMR", self.run_amrfinder,
                    fasta_files, out_path, threads,
                    amr_min_identity, amr_min_coverage,
                    amr_skip_mutations, amr_force_update)
                print()

            if not skip_modules.get('abricate', False):
                self.display_module_header(
                    "ABRicate", self.module_subtitles['ABRicate'])
                results['ABRicate'] = self._run_timed(
                    "ABRicate", self.run_abricate,
                    fasta_files, out_path, threads,
                    abricate_min_identity, abricate_min_coverage)
                print()

            if not skip_modules.get('mge', False):
                self.display_module_header(
                    "MGE profiling", self.module_subtitles['MGE'])
                results['MGE'] = self._run_timed(
                    "MGE", self.run_mge,
                    fasta_files, out_path, threads)
                print()

            # ---- Reporting ------------------------------------------
            if not skip_gene_centric:
                self.display_module_header(
                    "Gene-centric reports",
                    self.module_subtitles['Gene-centric Reporter'])
                results['Gene-centric'] = self._run_timed(
                    "Gene-centric", self.run_gene_centric_reports, out_path)
                print()

            if not skip_sample_centric:
                self.display_module_header(
                    "Sample-centric report",
                    self.module_subtitles['Sample-centric Reporter'])
                results['Sample-centric'] = self._run_timed(
                    "Sample-centric", self.run_sample_centric_report, out_path)
                print()

            # ---- Consolidate ----------------------------------------
            if not skip_gene_centric or not skip_sample_centric or not skip_comprehensive:
                self.copy_to_final_report(out_path)

            self._prune_by_report_level(out_path)

            # ---- Summary --------------------------------------------
            elapsed = str(datetime.now() - start_time).split('.')[0]
            ok = sum(1 for v in results.values() if v)
            total = len(results)

            print()
            print(f"{Color.BOLD}{Color.BRIGHT_GREEN}"
                  f"{'═' * 80}{Color.RESET}")
            if ok == total:
                self.print_success(
                    f"All {total} stage(s) succeeded in {elapsed}")
            else:
                self.print_warning(f"{ok}/{total} stage(s) succeeded in {elapsed}")

            print("\n📁 Final output:")
            print(f"   {out_path / DIR_FINAL}/")
            for item in sorted((out_path / DIR_FINAL).glob("*")):
                if item.is_file():
                    print(f"      📄 {item.name}")
                elif item.is_dir():
                    n = len(list(item.glob("*")))
                    print(f"      📂 {item.name}/ ({n} files)")

            if self.warnings:
                print(f"\n⚠  {len(self.warnings)} warning(s):")
                for w in self.warnings[:5]:
                    print(f"   • {w}")
                if len(self.warnings) > 5:
                    print(f"   … and {len(self.warnings) - 5} more (see log)")

            print(f"\n{Color.BOLD}{Color.BRIGHT_GREEN}"
                  f"{'═' * 80}{Color.RESET}")
            print(f"{Color.BOLD}{Color.BRIGHT_YELLOW}📚 Citation:{Color.RESET}")
            for line in CITATION_LINES:
                print(f"   {line}")
            print()

        except KeyboardInterrupt:
            self.print_error("Interrupted by user")
        except Exception as e:
            self.print_error(f"Fatal error: {e}")
            self.logger.error(traceback.format_exc())


# ======================================================================
# CLI
# ======================================================================

def main():
    parser = argparse.ArgumentParser(
        description="EnteroScope — Unified E. cloacae complex genomic surveillance",
        formatter_class=ColoredHelpFormatter,
        epilog=f"""
{ColoredHelpFormatter.BOLD}{ColoredHelpFormatter.GREEN}First-time setup{ColoredHelpFormatter.RESET}
  1. AMR database:
       enteroscope --update-amr-db

  2. MLST database (E. cloacae complex — PubMLST ecloacae scheme):
       # Quick install — no API key required (downloads pre-built data from GitHub)
       enteroscope --pull-mlst-db

       # OR fetch the latest data directly from PubMLST (needs API key)
       enteroscope --update-mlst-db

{ColoredHelpFormatter.BOLD}{ColoredHelpFormatter.GREEN}   PubMLST API key setup (one-time, for --update-mlst-db){ColoredHelpFormatter.RESET}
     1. Register or log in at  https://pubmlst.org/site-accounts
     2. From your profile, open "API keys" and generate a new key
     3. Install the helper if missing:    pip install mlstdb
     4. Connect:               mlstdb connect --db pubmlst --api-key
     5. Paste the API key when prompted
     6. Refresh the database:  enteroscope --update-mlst-db

     Note: --pull-mlst-db does NOT require an API key. Use it for the initial
     install on a new system, and use --update-mlst-db only when you want the
     very latest allele definitions straight from PubMLST (takes 10–20 min).

  3. MGE database (mobileOG-db Beatrix):
       enteroscope --pull-mge-db

{ColoredHelpFormatter.BOLD}{ColoredHelpFormatter.GREEN}Examples{ColoredHelpFormatter.RESET}
  # Basic run
  enteroscope -i "*.fna.gz" -o results --threads 8

  # Skip MGE and ABRicate
  enteroscope -i "*.fna" -o results --skip-mge --skip-abricate

  # Report levels
  enteroscope -i "*.fna" -o results --report-level final
  enteroscope -i "*.fna" -o results --report-level summary
  enteroscope -i "*.fna" -o results --report-level full

  # HPC / Docker
  enteroscope -i "*.fna" -o /scratch/results \\
              --tmpdir /scratch/tmp --threads 16 \\
              --report-level final
""",
    )

    # Positional inputs
    parser.add_argument('-i', '--input',
                        help='FASTA file, directory, or glob pattern '
                             '(.fna, .fasta, .fna.gz, .fasta.gz)')
    parser.add_argument('-o', '--output',
                        help='Output directory')
    parser.add_argument('-t', '--threads', type=int, default=2,
                        help='Total CPU threads (default: 2)')

    # Skip flags
    parser.add_argument('--skip-fasta-qc', action='store_true',
                        help='Skip FASTA QC + fastANI analysis')
    parser.add_argument('--skip-mlst', action='store_true',
                        help='Skip MLST analysis')
    parser.add_argument('--skip-hsp60', action='store_true',
                        help='Skip hsp60 cluster typing')
    parser.add_argument('--skip-amr', action='store_true',
                        help='Skip AMRFinderPlus AMR analysis')
    parser.add_argument('--skip-abricate', action='store_true',
                        help='Skip ABRicate database screening')
    parser.add_argument('--skip-mge', action='store_true',
                        help='Skip mobileOG-db MGE profiling')
    parser.add_argument('--skip-gene-centric', action='store_true',
                        help='Skip gene-centric reporter')
    parser.add_argument('--skip-sample-centric', action='store_true',
                        help='Skip sample-centric reporter')
    parser.add_argument('--skip-comprehensive', action='store_true',
                        help='Skip comprehensive reporter (master TSV)')

    # Module tuning
    parser.add_argument('--amr-min-identity', type=float,
                        help='Minimum identity for AMR hits (0..1)')
    parser.add_argument('--amr-min-coverage', type=float,
                        help='Minimum coverage for AMR hits (0..1)')
    parser.add_argument('--skip-amr-mutations', action='store_true',
                        help='Disable AMR point-mutation reporting')
    parser.add_argument('--amr-force-update', action='store_true',
                        help='Force AMR DB update before analysis')
    parser.add_argument('--abricate-minid', type=int, default=80,
                        help='Minimum identity for ABRicate hits (default: 80)')
    parser.add_argument('--abricate-mincov', type=int, default=80,
                        help='Minimum coverage for ABRicate hits (default: 80)')

    # DB management (and exit)
    parser.add_argument('--update-amr-db', action='store_true',
                        help='Update AMRFinderPlus database and exit')
    parser.add_argument('--force-update-amr-db', action='store_true',
                        help='Force complete AMR database update and exit')
    parser.add_argument('--pull-mlst-db', action='store_true',
                        help='Pull/refresh MLST database from GitHub and exit')
    parser.add_argument('--update-mlst-db', action='store_true',
                        help='Update MLST from PubMLST (API key) and exit')
    parser.add_argument('--pull-mge-db', action='store_true',
                        help='Pull/refresh mobileOG-db from GitHub and exit')

    # Runtime behaviour
    parser.add_argument('--report-level', choices=['final', 'summary', 'full'],
                        default='summary',
                        help='What to retain after the run (default: summary)')
    parser.add_argument('--keep-temp', action='store_true',
                        help='Do not delete temporary directories (debugging)')
    parser.add_argument('--clean-output', action='store_true',
                        help='Delete output directory before starting')
    parser.add_argument('--tmpdir',
                        help='Root for temporary working dirs '
                             '(also honours $ENTEROSCOPE_TMPDIR, $TMPDIR)')
    parser.add_argument('--quiet', action='store_true',
                        help='Suppress banner, quotes, and progress messages')
    parser.add_argument('-v', '--version', action='version',
                        version=f'EnteroScope {__version__}')

    args = parser.parse_args()

    orch = EnteroScopeOrchestrator(
        quiet=args.quiet,
        keep_temp=args.keep_temp,
        tmpdir=args.tmpdir,
    )

    # ---- DB-only commands ------------------------------------------
    if args.update_amr_db or args.force_update_amr_db:
        tmp_log = Path(orch._register_temp(orch._mkdtemp("enteroscope_amr_db_")))
        orch.setup_logging(tmp_log)
        orch.print_banner()
        success = orch.update_amr_database(force=args.force_update_amr_db)
        sys.exit(0 if success else 1)

    if args.pull_mlst_db or args.update_mlst_db:
        tmp_log = Path(orch._register_temp(orch._mkdtemp("enteroscope_mlst_db_")))
        orch.setup_logging(tmp_log)
        orch.print_banner()
        if args.pull_mlst_db:
            success = orch.pull_mlst_database()
        else:
            success = orch.update_mlst_database()
        sys.exit(0 if success else 1)

    if args.pull_mge_db:
        tmp_log = Path(orch._register_temp(orch._mkdtemp("enteroscope_mge_db_")))
        orch.setup_logging(tmp_log)
        orch.print_banner()
        success = orch.pull_mge_database()
        sys.exit(0 if success else 1)

    # ---- Main pipeline ---------------------------------------------
    if not args.input or not args.output:
        parser.error("Both -i/--input and -o/--output are required "
                     "(unless using a --*-db command).")

    if (args.report_level == 'final'
            and args.skip_gene_centric and args.skip_sample_centric):
        parser.error("--report-level final requires at least one reporter "
                     "(gene-centric or sample-centric) to run.")

    skip_modules = {
        'fasta_qc':  args.skip_fasta_qc,
        'mlst':      args.skip_mlst,
        'hsp60':     args.skip_hsp60,
        'amr':       args.skip_amr,
        'abricate':  args.skip_abricate,
        'mge':       args.skip_mge,
    }

    orch.run_complete_analysis(
        input_path=args.input,
        output_dir=args.output,
        threads=args.threads,
        skip_modules=skip_modules,
        skip_gene_centric=args.skip_gene_centric,
        skip_sample_centric=args.skip_sample_centric,
        skip_comprehensive=args.skip_comprehensive,
        amr_min_identity=args.amr_min_identity,
        amr_min_coverage=args.amr_min_coverage,
        amr_skip_mutations=args.skip_amr_mutations,
        amr_force_update=args.amr_force_update,
        abricate_min_identity=args.abricate_minid,
        abricate_min_coverage=args.abricate_mincov,
        clean_output=args.clean_output,
        report_level=args.report_level,
    )


if __name__ == "__main__":
    main()
