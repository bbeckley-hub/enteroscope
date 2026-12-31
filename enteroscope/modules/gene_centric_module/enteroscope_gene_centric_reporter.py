#!/usr/bin/env python3
"""
ENTEROSCOPE - Gene-Centric ECC Reporter
=======================================

Parses ENTEROSCOPE HTML summary outputs only (no TSV parsing):
  - mlst_summary.html
  - fastqc_summary.html  (or qc_summary.html)
  - hsp60_summary.html
  - enteroscope_mge_summary.html
  - <db>_summary_report.html  (abricate: card, resfinder, argannot,
    megares, ncbi, vfdb, bacmet2, plasmidfinder)
  - amrfinder_summary_report.html

Produces one interactive HTML report with 14 tabs:
  Summary | Sample Overview | QC | MLST | hsp60 | MGE |
  AMR | Virulence | BACMET | Plasmids | Patterns | Compare |
  Citation | Export

Author: Brown Beckley | University of Ghana Medical School
"""

import argparse
import io
import json
import re
import sys
import warnings
from collections import defaultdict, Counter
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
from bs4 import BeautifulSoup

warnings.filterwarnings('ignore')


# ============================================================
# CONSTANTS
# ============================================================
NOT_ASSIGNED = "Not Assigned"

AMR_ABRICATE_DBS = ['card', 'resfinder', 'argannot', 'megares', 'ncbi']
VIRULENCE_ABRICATE_DBS = ['vfdb']
BACMET_ABRICATE_DBS = ['bacmet2']
PLASMID_ABRICATE_DBS = ['plasmidfinder']
ALL_ABRICATE_DBS = (AMR_ABRICATE_DBS + VIRULENCE_ABRICATE_DBS
                    + BACMET_ABRICATE_DBS + PLASMID_ABRICATE_DBS)

# Gene-family filters per database (prefix match, case-insensitive)
GENE_FAMILIES = {
    'amr': {
        'Carbapenemase': ['blaVIM', 'blaIMP', 'blaNDM', 'blaKPC', 'blaOXA-48', 'blaOXA-181', 'blaGES'],
        'AmpC': ['blaACT', 'blaDHA', 'blaCMH', 'blaEC', 'blaMIR', 'blaACC'],
        'ESBL': ['blaCTX-M', 'blaSHV', 'blaTEM', 'blaPER', 'blaVEB'],
        'Aminoglycoside': ['aac', 'aad', 'aph', 'ant(', 'armA', 'rmt'],
        'Fluoroquinolone': ['qnr', 'oqx'],
        'Tetracycline': ['tet('],
        'Sulfonamide': ['sul1', 'sul2', 'sul3'],
        'Trimethoprim': ['dfr'],
        'Macrolide': ['erm', 'mph', 'mrx', 'msr', 'ere'],
        'Chloramphenicol': ['floR', 'cat', 'cml', 'fexA'],
        'Fosfomycin': ['fosA', 'fosC', 'fosX'],
        'Rifampin': ['arr'],
        'Quaternary ammonium': ['qacE'],
    },
    'vfdb': {
        'T6SS': ['tss', 'tag', 'hcp', 'vip', 'clpV', 'dotU', 'vgrG', 'tae4'],
        'Flagellar': ['flg', 'fli', 'flh', 'mot'],
        'Chemotaxis': ['che'],
        'Fimbrial': ['fim'],
        'Curli': ['csg'],
        'Iron uptake': ['ent', 'fep', 'iro', 'fur'],
        'Stress/Regulation': ['phoP', 'rcsB', 'rpoS'],
        'AcrAB efflux': ['acrA', 'acrB'],
    },
    'bacmet2': {
        'Metal': ['cop', 'cus', 'mer', 'ars', 'sil', 'pco', 'znt', 'czc'],
        'Biocide': ['qac', 'emr', 'mdf'],
    },
    'plasmidfinder': {
        'IncA': ['IncA'], 'IncF': ['IncF'], 'IncH': ['IncH'], 'IncI': ['IncI'],
        'IncL/M': ['IncL', 'IncM'], 'IncN': ['IncN'], 'IncP': ['IncP'],
        'IncQ': ['IncQ'], 'IncR': ['IncR'], 'IncX': ['IncX'], 'IncY': ['IncY'],
        'Col': ['Col'], 'Tra/Mob': ['Tra', 'Mob'],
    },
}

# Tab colors
TAB_COLORS = {
    'summary': '#0f766e',
    'sample_overview': '#059669',
    'qc': '#0891b2',
    'mlst': '#4338ca',
    'hsp60': '#d97706',
    'mge': '#7c3aed',
    'amr': '#dc2626',
    'virulence': '#9333ea',
    'bacmet': '#475569',
    'plasmids': '#0284c7',
    'patterns': '#14b8a6',
    'compare': '#ea580c',
    'aiguide': '#14b8a6',
    'calltoaction': '#059669',
    'citation': '#e11d48',
    'funding': '#43a047',
    'export': '#78350f',
}


def esc(v) -> str:
    """Escape a value for safe HTML embedding."""
    if v is None:
        return ""
    return (str(v).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


# ============================================================
# PARSER
# ============================================================
class EnteroscopeHTMLParser:
    """Parses ENTEROSCOPE HTML summary reports into structured dicts."""

    def normalize_sample_id(self, sample_id: str) -> str:
        sample = str(sample_id).strip()
        for ext in ('.fna', '.fasta', '.fa', '.gb', '.gbk', '.gbff',
                    '.txt', '.tsv', '.csv'):
            if sample.endswith(ext):
                sample = sample[:-len(ext)]
        if '/' in sample or '\\' in sample:
            sample = Path(sample).name
        return sample.strip()

    def _table_to_df(self, table) -> pd.DataFrame:
        if table is None:
            return pd.DataFrame()
        rows = table.find_all('tr')
        if not rows:
            return pd.DataFrame()
        headers = [th.get_text().strip() for th in rows[0].find_all(['th', 'td'])]
        data = []
        for row in rows[1:]:
            cols = row.find_all(['td', 'th'])
            if cols and len(cols) == len(headers):
                data.append([c.get_text().strip() for c in cols])
        return pd.DataFrame(data, columns=headers) if data else pd.DataFrame()

    def find_table_by_columns(self, soup, required: List[str]):
        """Find first table whose headers contain every required substring."""
        for table in soup.find_all('table'):
            headers = [th.get_text().strip().lower() for th in table.find_all('th')]
            if not headers:
                continue
            if all(any(r.lower() in h for h in headers) for r in required):
                return table
        return None

    # ------------------------------------------------------------------
    def parse_mlst_summary(self, path: Path) -> Dict[str, Any]:
        soup = BeautifulSoup(path.read_text(encoding='utf-8'), 'html.parser')
        table = self.find_table_by_columns(soup, ['Sample', 'ST', 'Status'])
        df = self._table_to_df(table)
        if df.empty:
            return {'per_sample': {}, 'loci_columns': []}
        df.columns = [c.strip() for c in df.columns]
        sample_col = next((c for c in df.columns if 'sample' in c.lower()),
                          df.columns[0])
        non_loci = {'Sample', 'ST', 'Status', 'Allele Profile'}
        loci_cols = [c for c in df.columns if c not in non_loci and c.strip()]
        per_sample = {}
        for _, row in df.iterrows():
            sid = self.normalize_sample_id(row.get(sample_col, ''))
            if not sid:
                continue
            entry = {
                'ST': str(row.get('ST', NOT_ASSIGNED)).strip(),
                'status': str(row.get('Status', NOT_ASSIGNED)).strip(),
                'allele_profile': str(row.get('Allele Profile', '')).strip(),
            }
            for loci in loci_cols:
                entry[loci] = str(row.get(loci, '')).strip()
            per_sample[sid] = entry
        return {'per_sample': per_sample, 'loci_columns': loci_cols}

    # ------------------------------------------------------------------
    def parse_fastqc_summary(self, path: Path) -> Dict[str, Any]:
        soup = BeautifulSoup(path.read_text(encoding='utf-8'), 'html.parser')
        table = self.find_table_by_columns(
            soup, ['Filename', 'Total Sequences'])
        df = self._table_to_df(table)
        if df.empty:
            return {'per_sample': {}}
        df.columns = [c.strip() for c in df.columns]
        filename_col = next((c for c in df.columns if 'filename' in c.lower()),
                            df.columns[0])
        per_sample = {}
        for _, row in df.iterrows():
            sid = self.normalize_sample_id(row.get(filename_col, ''))
            if not sid:
                continue
            entry = {}
            for col in df.columns:
                if col == filename_col:
                    continue
                val = row[col]
                if pd.isna(val) or val == '':
                    entry[col] = 'ND'
                else:
                    entry[col] = str(val).strip()
            species_raw = entry.get('Species', '')
            if ' - ECC confirmed: ' in species_raw:
                sp, ecc = species_raw.split(' - ECC confirmed: ', 1)
                entry['species'] = sp.strip()
                entry['ecc_confirmed'] = ecc.strip()
            else:
                entry['species'] = species_raw
                entry['ecc_confirmed'] = 'NA'
            per_sample[sid] = entry
        return {'per_sample': per_sample}

    # ------------------------------------------------------------------
    def parse_hsp60_summary(self, path: Path) -> Dict[str, Any]:
        soup = BeautifulSoup(path.read_text(encoding='utf-8'), 'html.parser')
        table = self.find_table_by_columns(soup, ['Sample', 'Cluster'])
        df = self._table_to_df(table)
        if df.empty:
            return {'per_sample': {}}
        df.columns = [c.strip() for c in df.columns]
        per_sample = {}
        for _, row in df.iterrows():
            sid = self.normalize_sample_id(row.get('Sample', ''))
            if not sid:
                continue
            per_sample[sid] = {
                'status': str(row.get('Status', NOT_ASSIGNED)).strip(),
                'cluster': str(row.get('Cluster', NOT_ASSIGNED)).strip(),
                'sutton': str(row.get('Sutton et al.', NOT_ASSIGNED)).strip(),
                'wu': str(row.get('Wu et al.', NOT_ASSIGNED)).strip(),
                'identity': str(row.get('% Identity', NOT_ASSIGNED)).strip(),
                'assembly': str(row.get('Assembly', NOT_ASSIGNED)).strip(),
                'contigs': str(row.get('Contigs', NOT_ASSIGNED)).strip(),
            }
        return {'per_sample': per_sample}

    # ------------------------------------------------------------------
    def parse_mge_summary(self, path: Path) -> Dict[str, Any]:
        soup = BeautifulSoup(path.read_text(encoding='utf-8'), 'html.parser')
        table = self.find_table_by_columns(
            soup, ['Sample', 'Status', 'Integr.'])
        df = self._table_to_df(table)
        if df.empty:
            return {'per_sample': {}, 'note': '', 'runtime': ''}
        df.columns = [c.strip() for c in df.columns]
        per_sample = {}
        for _, row in df.iterrows():
            sid = self.normalize_sample_id(row.get('Sample', ''))
            if not sid:
                continue
            entry = {'status_hits': str(row.get('Status / Hits', '0')).strip()}
            for col in df.columns:
                if col in ('Sample', 'Status / Hits'):
                    continue
                v = str(row.get(col, '0')).strip()
                try:
                    entry[col] = int(v.replace(',', ''))
                except ValueError:
                    entry[col] = v
            per_sample[sid] = entry
        note = ''
        for tag in soup.find_all(string=re.compile(r'Interpretation note', re.I)):
            p = tag.find_parent()
            if p:
                raw = p.get_text(' ', strip=True)
                raw = re.sub(r'^Interpretation note\s*:?\s*', '', raw, flags=re.I)
                if len(raw) > 40:
                    note = raw
                    break
        runtime = ''
        for div in soup.find_all('div'):
            text = div.get_text(' ', strip=True)
            if re.search(r'runtime', text, re.I):
                m = re.search(r'(\d+\.?\d*)\s*s\b', text)
                if m:
                    runtime = m.group(1) + 's'
                    break
        return {'per_sample': per_sample, 'note': note, 'runtime': runtime}
    def parse_abricate_summary(self, path: Path, db_name: str) -> Dict[str, Any]:
        soup = BeautifulSoup(path.read_text(encoding='utf-8'), 'html.parser')
        genes_table = self.find_table_by_columns(soup, ['Genome', 'Genes Detected'])
        freq_table = self.find_table_by_columns(
            soup, ['Gene', 'Frequency', 'Genomes'])
        genes_df = self._table_to_df(genes_table)
        freq_df = self._table_to_df(freq_table)

        genes_by_genome: Dict[str, List[str]] = {}
        if not genes_df.empty:
            genes_df.columns = [c.strip() for c in genes_df.columns]
            genome_col = next((c for c in genes_df.columns if 'genome' in c.lower()),
                              genes_df.columns[0])
            detected_col = next((c for c in genes_df.columns
                                 if 'detected' in c.lower()), None)
            if detected_col:
                for _, row in genes_df.iterrows():
                    sid = self.normalize_sample_id(row.get(genome_col, ''))
                    if not sid:
                        continue
                    raw = str(row.get(detected_col, '')).strip()
                    if raw.lower() in ('', 'nan', 'none'):
                        genes_by_genome[sid] = []
                    else:
                        genes_by_genome[sid] = [g.strip() for g in raw.split(',')
                                                if g.strip()]

        gene_frequencies: Dict[str, Dict] = {}
        if not freq_df.empty:
            freq_df.columns = [c.strip() for c in freq_df.columns]
            for _, row in freq_df.iterrows():
                gene = str(row.get('Gene', '')).strip()
                if not gene:
                    continue
                try:
                    count = int(str(row.get('Frequency', '0')).strip().replace(',', ''))
                except ValueError:
                    count = 0
                genomes_raw = str(row.get('Genomes', '')).strip()
                genomes = [self.normalize_sample_id(g.strip())
                           for g in genomes_raw.split(',') if g.strip()]
                gene_frequencies[gene] = {
                    'count': count,
                    'genomes': genomes,
                    'database': db_name,
                }
        return {
            'database': db_name,
            'genes_by_genome': genes_by_genome,
            'gene_frequencies': gene_frequencies,
        }

    # ------------------------------------------------------------------
    def detect_file_type(self, path: Path) -> Optional[str]:
        name = path.name.lower()
        if 'mlst' in name:
            return 'mlst'
        if 'fastqc' in name or ('qc' in name and 'summary' in name):
            return 'qc'
        if 'hsp60' in name:
            return 'hsp60'
        if 'mge' in name:
            return 'mge'
        for db in ALL_ABRICATE_DBS:
            if db in name:
                return f'abricate_{db}'
        if 'amrfinder' in name:
            return 'amrfinder'
        if 'amr' in name and 'abricate' not in name:
            return 'amrfinder'
        try:
            title = BeautifulSoup(
                path.read_text(encoding='utf-8'), 'html.parser').find('title')
            if title:
                text = title.get_text().lower()
                if 'mlst' in text:
                    return 'mlst'
                if 'qc' in text or 'fastqc' in text:
                    return 'qc'
                if 'hsp60' in text:
                    return 'hsp60'
                if 'mge' in text:
                    return 'mge'
                if 'abricate' in text:
                    for db in ALL_ABRICATE_DBS:
                        if db in text:
                            return f'abricate_{db}'
                if 'amrfinder' in text:
                    return 'amrfinder'
        except Exception:
            pass
        return None

    def discover(self, input_dir: Path) -> Dict[str, Path]:
        found: Dict[str, Path] = {}
        for p in sorted(input_dir.glob('*.html')):
            t = self.detect_file_type(p)
            if t and t not in found:
                found[t] = p
        return found


# ============================================================
# ANALYZER
# ============================================================
class EnteroscopeAnalyzer:
    """Build cross-genome distributions and gene-centric tables."""

    def integrate(self, parsed: Dict[str, Any]) -> Dict[str, Any]:
        """Assemble the unified integrated_data dict used by the generator."""
        samples: Dict[str, Dict[str, Any]] = {}

        def ensure(sid):
            if sid not in samples:
                samples[sid] = {
                    'typing': {},
                    'mlst': {},
                    'qc': {},
                    'hsp60': {},
                    'mge': {},
                    'abricate': {},
                    'amrfinder': {},
                }
            return samples[sid]

        # MLST
        for sid, d in parsed.get('mlst', {}).get('per_sample', {}).items():
            s = ensure(sid)
            s['mlst'] = d
            s['typing']['MLST'] = d.get('ST', NOT_ASSIGNED)

        # FastQC
        for sid, d in parsed.get('qc', {}).get('per_sample', {}).items():
            s = ensure(sid)
            s['qc'] = d
            s['typing']['Species'] = d.get('species', NOT_ASSIGNED)
            s['typing']['N50'] = d.get('N50', NOT_ASSIGNED)
            s['typing']['ECC_confirmed'] = d.get('ecc_confirmed', NOT_ASSIGNED)

        # hsp60
        for sid, d in parsed.get('hsp60', {}).get('per_sample', {}).items():
            s = ensure(sid)
            s['hsp60'] = d
            s['typing']['Cluster'] = d.get('cluster', NOT_ASSIGNED)
            s['typing']['Sutton'] = d.get('sutton', NOT_ASSIGNED)
            s['typing']['Wu'] = d.get('wu', NOT_ASSIGNED)
            s['typing']['Status'] = d.get('status', NOT_ASSIGNED)

        # MGE
        for sid, d in parsed.get('mge', {}).get('per_sample', {}).items():
            s = ensure(sid)
            s['mge'] = d
            s['typing']['MGE_hits'] = d.get('status_hits', NOT_ASSIGNED)

        # Abricate
        for db, d in parsed.get('abricate', {}).items():
            for sid, genes in d.get('genes_by_genome', {}).items():
                s = ensure(sid)
                s['abricate'][db] = genes

        # AMRfinder (stored as 'amrfinder' pseudo-abricate)
        amr = parsed.get('amrfinder')
        if amr:
            for sid, genes in amr.get('genes_by_genome', {}).items():
                s = ensure(sid)
                s['abricate']['amrfinder'] = genes

        # Virulence gene set for compare + expander (from vfdb)
        for sid, s in samples.items():
            s['virulence'] = list(s.get('abricate', {}).get('vfdb', []))

        # Gene frequencies merged
        gene_centric = self._build_gene_centric(parsed)

        # Patterns
        patterns = self._build_patterns(samples)

        return {
            'samples': samples,
            'gene_centric': gene_centric,
            'patterns': patterns,
            'metadata': {'analysis_date': datetime.now().strftime('%Y-%m-%d %H:%M:%S')},
            'mge_note': parsed.get('mge', {}).get('note', ''),
            'mge_runtime': parsed.get('mge', {}).get('runtime', ''),
            'mlst_loci': parsed.get('mlst', {}).get('loci_columns', []),
        }

    def _build_gene_centric(self, parsed: Dict[str, Any]) -> Dict[str, Any]:
        gc = {
            'amr_databases': {},
            'virulence_databases': {},
            'bacmet_databases': {},
            'plasmid_databases': {},
        }
        abricate = parsed.get('abricate', {})
        amr = parsed.get('amrfinder')
        if amr:
            entries = self._freq_to_list(amr['gene_frequencies'], 'amrfinder')
            if entries:
                gc['amr_databases']['amrfinder'] = entries
        for db, d in abricate.items():
            entries = self._freq_to_list(d['gene_frequencies'], db)
            if not entries:
                continue
            if db in VIRULENCE_ABRICATE_DBS:
                gc['virulence_databases'][db] = entries
            elif db in BACMET_ABRICATE_DBS:
                gc['bacmet_databases'][db] = entries
            elif db in PLASMID_ABRICATE_DBS:
                gc['plasmid_databases'][db] = entries
            else:
                gc['amr_databases'][db] = entries
        return gc

    @staticmethod
    def _freq_to_list(freq: Dict[str, Dict], db_label: str) -> List[Dict]:
        out = []
        for gene, d in freq.items():
            out.append({
                'gene': gene,
                'database': db_label.upper() if db_label != 'amrfinder' else 'AMRfinder',
                'count': d.get('count', 0),
                'genomes': d.get('genomes', []),
            })
        out.sort(key=lambda x: x['count'], reverse=True)
        return out

    def _build_patterns(self, samples: Dict[str, Dict]) -> Dict[str, Any]:
        P = {
            'mlst_distribution': Counter(),
            'cluster_distribution': Counter(),
            'sutton_distribution': Counter(),
            'wu_distribution': Counter(),
            'species_distribution': Counter(),
            'status_distribution': Counter(),
            'mlst_cluster': defaultdict(list),
            'mlst_species': defaultdict(list),
            'cluster_species': defaultdict(list),
            'mlst_cluster_species': defaultdict(list),
        }
        for sid, s in samples.items():
            t = s.get('typing', {})

            def ok(v):
                return v and v not in ('Not Assigned', 'NA', 'ND', '')

            mlst = t.get('MLST', NOT_ASSIGNED)
            cluster = t.get('Cluster', NOT_ASSIGNED)
            sutton = t.get('Sutton', NOT_ASSIGNED)
            wu = t.get('Wu', NOT_ASSIGNED)
            species = t.get('Species', NOT_ASSIGNED)
            status = t.get('Status', NOT_ASSIGNED)

            if ok(mlst):
                P['mlst_distribution'][mlst] += 1
            if ok(cluster):
                P['cluster_distribution'][cluster] += 1
            if ok(sutton):
                P['sutton_distribution'][sutton] += 1
            if ok(wu):
                P['wu_distribution'][wu] += 1
            if ok(species):
                P['species_distribution'][species] += 1
            if ok(status):
                P['status_distribution'][status] += 1

            if ok(mlst) and ok(cluster):
                P['mlst_cluster'][f"{mlst} - {cluster}"].append(sid)
            if ok(mlst) and ok(species):
                P['mlst_species'][f"{mlst} - {species}"].append(sid)
            if ok(cluster) and ok(species):
                P['cluster_species'][f"{cluster} - {species}"].append(sid)
            if ok(mlst) and ok(cluster) and ok(species):
                P['mlst_cluster_species'][f"{mlst} - {cluster} - {species}"].append(sid)

        return {
            'mlst_distribution': dict(P['mlst_distribution']),
            'cluster_distribution': dict(P['cluster_distribution']),
            'sutton_distribution': dict(P['sutton_distribution']),
            'wu_distribution': dict(P['wu_distribution']),
            'species_distribution': dict(P['species_distribution']),
            'status_distribution': dict(P['status_distribution']),
            'mlst_cluster': dict(P['mlst_cluster']),
            'mlst_species': dict(P['mlst_species']),
            'cluster_species': dict(P['cluster_species']),
            'mlst_cluster_species': dict(P['mlst_cluster_species']),
        }


# ============================================================
# HTML GENERATOR
# ============================================================
class EnteroscopeHTMLGenerator:
    """Renders the interactive HTML report."""

    def __init__(self):
        self.tab_colors = TAB_COLORS

    # ---------- reusable helpers ----------
    def _stat_card(self, value, label, color='#0f766e'):
        return f'''
        <div class="stat-card" style="background: linear-gradient(135deg, {color} 0%, {color}dd 100%);">
            <div class="stat-value">{esc(value)}</div>
            <div class="stat-label">{esc(label)}</div>
        </div>'''

    def _alert(self, kind, html_body):
        return f'<div class="alert-box alert-{kind}">{html_body}</div>'

    def _search_single(self, table_id, placeholder='Search...'):
        return f"""
        <input type="text" class="search-box" id="search-{table_id}"
               onkeyup="searchTable('{table_id}', 'search-{table_id}')"
               placeholder="🔍 {esc(placeholder)}">"""

    def _search_pair(self, table_id, placeholder='Search...'):
        return f'''
        <input type="text" class="search-box" id="search-{table_id}"
               onkeyup="searchTable('{table_id}', 'search-{table_id}')"
               placeholder="🔍 {esc(placeholder)}">
        <input type="text" class="search-box" id="highlight-{table_id}"
               onkeyup="highlightGenome('{table_id}', 'highlight-{table_id}')"
               placeholder="🔍 Highlight genomes containing text">'''

    def _grouping_dropdown(self, table_id):
        return f'''
        <div class="grouping-controls">
            <strong><i class="fas fa-layer-group"></i> Group genomes by:</strong>
            <select class="group-select" onchange="groupGenomesByTyping('{table_id}', this.value)">
                <option value="">— None (flat list) —</option>
                <optgroup label="Single field">
                    <option value="MLST">MLST</option>
                    <option value="Cluster">hsp60 Cluster</option>
                    <option value="Species">Species</option>
                    <option value="Status">hsp60 Status</option>
                </optgroup>
                <optgroup label="Two fields">
                    <option value="MLST-Cluster">MLST + Cluster</option>
                    <option value="MLST-Species">MLST + Species</option>
                    <option value="Cluster-Species">Cluster + Species</option>
                </optgroup>
                <optgroup label="Three fields">
                    <option value="MLST-Cluster-Species">MLST + Cluster + Species</option>
                </optgroup>
            </select>
            <button class="group-btn" onclick="resetGenomeList('{table_id}')">
                <i class="fas fa-undo"></i> Reset</button>
        </div>'''

    def _filter_buttons(self, table_id, families):
        if families is None:
            families = {}
        html = f"""<div class="action-buttons">
            <button class="action-btn btn-primary"
                onclick="exportTableToCSV('{table_id}', '{table_id}.csv')">
                <i class="fas fa-download"></i> Export</button>"""
        for fam, patterns in families.items():
            if isinstance(patterns, list) and len(patterns) > 1:
                joined = ','.join(patterns)
                html += (f"""<button class="action-btn btn-info"
                    onclick="filterByFamilies('{table_id}', '{esc(joined)}')">
                    <i class="fas fa-filter"></i> {esc(fam)}</button>""")
            else:
                token = patterns[0] if isinstance(patterns, list) else patterns
                html += (f"""<button class="action-btn btn-info"
                    onclick="document.getElementById('search-{table_id}').value='{esc(token)}';"""
                         f"""searchTable('{table_id}','search-{table_id}')">
                    <i class="fas fa-filter"></i> {esc(fam)}</button>""")
        html += (f"""<button class="action-btn btn-light"
            onclick="document.getElementById('search-{table_id}').value='';"""
                 f"""searchTable('{table_id}','search-{table_id}');"""
                 f"""document.querySelectorAll('#{table_id} tbody tr').forEach(function(r){{r.style.display='';}});">
            <i class="fas fa-sync"></i> Clear</button></div>""")
        return html
    def _gene_table_rows(self, gene_list, total_samples):
        rows = ''
        for g in gene_list:
            pct = (g['count'] / total_samples * 100) if total_samples else 0
            tags = ''.join(f'<span class="genome-tag">{esc(x)}</span>'
                           for x in g.get('genomes', []))
            rows += (f'<tr><td><strong>{esc(g["gene"])}</strong></td>'
                     f'<td>{esc(g.get("database", ""))}</td>'
                     f'<td><strong>{g["count"]}</strong></td>'
                     f'<td>{pct:.1f}%</td>'
                     f'<td><div class="genome-list">{tags}</div></td></tr>')
        return rows

    def _gene_table(self, table_id, title, gene_list, total_samples, filters=None):
        rows = self._gene_table_rows(gene_list, total_samples)
        return f"""
        <h3><i class="fas fa-list"></i> {esc(title)}</h3>
        {self._filter_buttons(table_id, filters or {})}
        {self._grouping_dropdown(table_id)}
        {self._search_pair(table_id, f'Search {title}...')}
        <div class="master-scrollable-container">
            <table id="{table_id}" class="data-table">
                <thead><tr>
                    <th data-sort="string">Gene</th>
                    <th data-sort="string">Database</th>
                    <th data-sort="number">Count</th>
                    <th data-sort="number">%</th>
                    <th data-sort="string">Genomes (scrollable)</th>
                </tr></thead>
                <tbody>{rows}</tbody>
            </table>
        </div>"""
    def _combo_table(self, table_id, title, combo_dict):
        if not combo_dict:
            return f'<p class="note">No data for {esc(title)}.</p>'
        total = sum(len(s) for s in combo_dict.values())
        rows = ''
        for combo, samples in sorted(combo_dict.items(),
                                     key=lambda x: len(x[1]), reverse=True):
            tags = ''.join(f'<span class="genome-tag">{esc(s)}</span>'
                           for s in samples)
            pct = (len(samples) / total * 100) if total else 0
            rows += (f'<tr><td><strong>{esc(combo)}</strong></td>'
                     f'<td>{len(samples)}</td>'
                     f'<td>{pct:.1f}%</td>'
                     f'<td><div class="genome-list">{tags}</div></td></tr>')
        return f"""
        <h3>🔗 {esc(title)}</h3>
        {self._filter_buttons(table_id, {})}
        {self._search_pair(table_id, f'Search {title}...')}
        <div class="master-scrollable-container">
            <table id="{table_id}" class="data-table">
                <thead><tr>
                    <th data-sort="string">{esc(title)}</th>
                    <th data-sort="number">Count</th>
                    <th data-sort="number">%</th>
                    <th data-sort="string">Samples</th>
                </tr></thead>
                <tbody>{rows}</tbody>
            </table>
        </div>"""
    def _database_cards(self, gene_dict):
        if not gene_dict:
            return ''
        html = ('<h3 style="margin-top:20px;"><i class="fas fa-database"></i> '
                'Database Summary</h3>'
                '<div style="display:grid;grid-template-columns:'
                'repeat(auto-fit,minmax(280px,1fr));gap:20px;margin:20px 0;">')
        for db, genes in gene_dict.items():
            label = db.upper() if db != 'amrfinder' else 'AMRfinder'
            top = ', '.join(f"{g['gene']} ({g['count']})" for g in genes[:3])
            total = sum(g['count'] for g in genes)
            html += f'''<div class="database-section">
                <h4>{esc(label)}</h4>
                <p><strong>{len(genes)} unique genes</strong>
                (Total occurrences: {total})</p>
                <p>Top genes: {esc(top)}</p></div>'''
        html += '</div>'
        return html
    def _biology_cards(self, categories):
        """Biology explainer cards for each MGE category — one card per category."""
        INFO = {
            'Integr.': ('Integration (Integrases)',
                        'Enzymes that mediate site-specific recombination — they insert '
                        'mobile elements into the chromosome or plasmids.'),
            'Transfer': ('Conjugal Transfer',
                         'Type IV secretion system components and relaxases that enable '
                         'horizontal gene transfer between cells.'),
            'Stab.': ('Stability (Partition)',
                      'Partition systems (e.g. parA / parB) that ensure plasmid retention '
                      'during cell division.'),
            'Phage': ('Phage Proteins',
                      'Structural and functional proteins from integrated bacteriophages '
                      '(prophages).'),
            'Repl.': ('Replication',
                      'Replication initiation proteins (Rep) for plasmid and phage genomes.'),
            'IS-assoc.': ('IS-Associated',
                          'Insertion sequence (IS) elements — small mobile DNAs that can '
                          'disrupt genes or mobilise adjacent DNA.'),
            'ICE-assoc.': ('ICE-Associated',
                           'Integrative and Conjugative Elements — self-transmissible '
                           'genomic islands combining phage and plasmid features.'),
            'Plasmid-assoc.': ('Plasmid-Associated',
                               'Proteins involved in plasmid biology, including replication '
                               'and partitioning factors.'),
            'Phage-assoc.': ('Phage-Associated',
                             'Accessory phage-related genes (lysins, tail fibres, '
                             'regulatory proteins).'),
            'Key MGE': ('Key MGE Markers',
                        'High-confidence markers of active mobility — tra, mob, rep, and '
                        'integrase families.'),
            'ECC markers': ('ECC-Specific Markers',
                            'Enterobacter cloacae complex-specific mobile element markers '
                            'curated in the ECC database.'),
        }
        if not categories:
            return ''
        html = '<h3>\U0001f9ec <i class="fas fa-book-open"></i> What the MGE Categories Mean</h3>'
        html += ('<p style="margin-bottom:15px;color:#475569;">Each mobileOG-db hit is '
                 'classified into one or more functional categories. Read below to '
                 'interpret what each category means biologically.</p>')
        html += ('<div style="display:grid;grid-template-columns:'
                 'repeat(auto-fit,minmax(300px,1fr));gap:15px;margin:20px 0;">')
        for cat in categories:
            title, desc = INFO.get(cat, (cat, 'Mobile genetic element category from mobileOG-db.'))
            html += (f'<div class="database-section" '
                     f'style="margin:0;padding:18px;border-left:4px solid {TAB_COLORS["mge"]};">'
                     f'<h4 style="font-size:1em;margin-bottom:8px;">{esc(title)} '
                     f'<span style="font-size:0.8em;color:#64748b;font-weight:400;">({esc(cat)})</span></h4>'
                     f'<p style="font-size:0.88em;color:#475569;line-height:1.5;">{esc(desc)}</p></div>')
        html += '</div>'
        return html


    # ---------- CSS (recolored) ----------
    def _get_css(self):
        root_vars = ''.join(
            f"  --{k}-color: {v};\n" for k, v in TAB_COLORS.items()
        )
        return f'''
<style>
:root{{
{root_vars}}}
*{{margin:0;padding:0;box-sizing:border-box}}
body{{font-family:'Segoe UI',Tahoma,Geneva,Verdana,sans-serif;line-height:1.6;color:#333;background:#f5f5f5;min-width:1200px}}
.container{{max-width:none;margin:0 auto;padding:20px;width:100%;overflow-x:auto}}
.main-header{{background:linear-gradient(135deg,#0f172a 0%,#0f766e 100%);color:white;padding:30px;border-radius:15px;box-shadow:0 10px 30px rgba(0,0,0,.2);margin-bottom:30px;text-align:center}}
.main-header h1{{font-size:2.8em;margin-bottom:10px;color:white}}
.metadata-bar{{background:rgba(255,255,255,.1);padding:15px;border-radius:10px;margin:20px 0;display:flex;justify-content:space-around;flex-wrap:wrap;gap:15px;backdrop-filter:blur(10px)}}
.metadata-item{{display:flex;align-items:center;gap:8px;font-size:.95em;color:white}}
.dashboard-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:20px;margin-bottom:30px}}
.dashboard-card{{background:white;padding:20px;border-radius:12px;box-shadow:0 5px 20px rgba(0,0,0,.1);text-align:center;transition:all .3s ease;cursor:pointer;border-left:5px solid;position:relative;overflow:hidden}}
.dashboard-card:hover{{transform:translateY(-10px);box-shadow:0 15px 30px rgba(0,0,0,.2)}}
.dashboard-card .card-number{{font-size:2.5em;font-weight:bold;margin:10px 0;background:linear-gradient(90deg,#0f766e,#14b8a6);-webkit-background-clip:text;-webkit-text-fill-color:transparent}}
.dashboard-card .card-label{{font-size:.9em;color:#555;font-weight:600}}
.card-summary{{border-left-color:var(--summary-color)}}
.card-mlst{{border-left-color:var(--mlst-color)}}
.card-hsp60{{border-left-color:var(--hsp60-color)}}
.card-amr{{border-left-color:var(--amr-color)}}
.card-virulence{{border-left-color:var(--virulence-color)}}
.card-mge{{border-left-color:var(--mge-color)}}
.card-qc{{border-left-color:var(--qc-color)}}
.card-patterns{{border-left-color:var(--patterns-color)}}
.tab-navigation{{display:flex;gap:5px;margin-bottom:20px;flex-wrap:wrap;background:white;padding:15px;border-radius:12px;box-shadow:0 5px 20px rgba(0,0,0,.1);position:sticky;top:10px;z-index:100}}
.tab-button{{padding:10px 16px;background:#f5f5f5;border:none;border-radius:8px;cursor:pointer;font-weight:600;color:#666;transition:all .3s ease;display:flex;align-items:center;gap:6px;font-size:.88em}}
.tab-button.active{{color:white;background:#0f766e}}
.tab-button:hover{{background:#ccfbf1;color:#115e59}}
.tab-button.active:hover{{background:#0f766e;color:white}}
.tab-content{{display:none;background:white;padding:30px;border-radius:15px;box-shadow:0 10px 30px rgba(0,0,0,.1);margin-bottom:30px;animation:fadeIn .5s ease;width:100%;overflow-x:auto}}
.tab-content.active{{display:block}}
@keyframes fadeIn{{from{{opacity:0;transform:translateY(20px)}}to{{opacity:1;transform:translateY(0)}}}}
.section-header{{color:#2c3e50;margin-bottom:25px;padding-bottom:15px;border-bottom:3px solid;font-size:1.8em;display:flex;align-items:center;justify-content:space-between}}
.summary-header{{border-color:var(--summary-color)}}
.sample_overview-header{{border-color:var(--sample_overview-color)}}
.qc-header{{border-color:var(--qc-color)}}
.mlst-header{{border-color:var(--mlst-color)}}
.hsp60-header{{border-color:var(--hsp60-color)}}
.mge-header{{border-color:var(--mge-color)}}
.amr-header{{border-color:var(--amr-color)}}
.virulence-header{{border-color:var(--virulence-color)}}
.bacmet-header{{border-color:var(--bacmet-color)}}
.plasmids-header{{border-color:var(--plasmids-color)}}
.patterns-header{{border-color:var(--patterns-color)}}
.compare-header{{border-color:var(--compare-color)}}
.citation-header{{border-color:var(--citation-color)}}
.export-header{{border-color:var(--export-color)}}
.data-table{{width:100%;border-collapse:collapse;margin:20px 0;font-size:.95em;box-shadow:0 2px 10px rgba(0,0,0,.1);border-radius:8px;overflow:hidden}}
.data-table th{{background:#2c3e50;color:white;padding:14px;text-align:left;font-weight:600;position:sticky;top:0;white-space:nowrap;cursor:pointer}}
.data-table th:hover{{background:#1a252f}}
.data-table td{{padding:12px;border-bottom:1px solid #e0e0e0;vertical-align:top}}
.data-table tr:hover td{{background:#f8f9fa}}
.scrollable-table{{max-height:600px;overflow-y:auto;border:1px solid #e0e0e0;border-radius:8px;margin:20px 0;width:100%}}
.master-scrollable-container{{width:100%;overflow-x:auto;border:1px solid #e0e0e0;border-radius:8px;margin:20px 0}}
.gene-centric-table{{table-layout:fixed;width:auto}}
.gene-centric-table th:first-child,.gene-centric-table td:first-child{{width:200px;word-break:break-word}}
.gene-centric-table th:nth-child(2),.gene-centric-table td:nth-child(2){{width:120px;word-break:break-word}}
.gene-centric-table th:nth-child(3),.gene-centric-table td:nth-child(3){{width:80px;text-align:center}}
.gene-centric-table th:nth-child(4),.gene-centric-table td:nth-child(4){{width:110px;text-align:center}}
.gene-centric-table th:last-child,.gene-centric-table td:last-child{{width:700px}}
.genome-list{{display:flex;flex-wrap:wrap;gap:6px;padding:8px;background:#f8f9fa;border-radius:5px;width:100%;max-height:280px;overflow:auto;box-sizing:border-box}}
.genome-group{{margin-bottom:10px;width:100%;box-sizing:border-box}}
.genome-group-header{{font-weight:bold;background:#e0e0e0;padding:5px 10px;border-radius:4px;margin:6px 0;font-size:.9em;display:inline-block;max-width:100%;word-break:break-word}}
.genome-group-tags{{display:flex;flex-wrap:wrap;gap:6px;margin-left:10px;max-width:calc(100% - 10px)}}
.genome-tag{{display:inline-block;background:#ccfbf1;color:#115e59;padding:4px 12px;border-radius:12px;font-size:.9em;border:1px solid #5eead4;white-space:nowrap;margin:2px;max-width:100%}}
.genome-tag.highlight{{background:#ffff99 !important;color:#000 !important;border:1px solid #ffc107}}
.search-box{{width:100%;padding:12px;margin-bottom:12px;border:2px solid #e0e0e0;border-radius:8px;font-size:1em;transition:all .3s ease}}
.search-box:focus{{outline:none;border-color:#0f766e;box-shadow:0 0 0 3px rgba(15,118,110,.15)}}
.badge{{display:inline-block;padding:5px 15px;border-radius:20px;font-size:.85em;font-weight:600;margin:2px}}
.badge-mrsa{{background:#8B0000;color:white}}
.badge-mssa{{background:#4682B4;color:white}}
.badge-critical{{background:#DC143C;color:white}}
.alert-box{{padding:20px;border-radius:10px;margin:20px 0;display:flex;align-items:flex-start;gap:20px;border-left:5px solid}}
.alert-success{{background:#d4edda;color:#155724;border-left-color:#28a745}}
.alert-warning{{background:#fff3cd;color:#856404;border-left-color:#ffc107}}
.alert-danger{{background:#f8d7da;color:#721c24;border-left-color:#dc3545}}
.alert-info{{background:#d1ecf1;color:#0c5460;border-left-color:#17a2b8}}
.action-buttons{{display:flex;gap:10px;margin:20px 0;flex-wrap:wrap}}
.action-btn{{padding:10px 20px;border:none;border-radius:8px;cursor:pointer;font-weight:600;display:flex;align-items:center;gap:8px;transition:all .3s ease;text-decoration:none}}
.action-btn:hover{{transform:translateY(-2px);box-shadow:0 5px 15px rgba(0,0,0,.2)}}
.btn-primary{{background:#0f766e;color:white}}
.btn-success{{background:#28a745;color:white}}
.btn-danger{{background:#dc3545;color:white}}
.btn-warning{{background:#ffc107;color:black}}
.btn-info{{background:#0891b2;color:white}}
.btn-secondary{{background:#6c757d;color:white}}
.btn-light{{background:#f8f9fa;color:#212529;border:1px solid #dee2e6}}
.database-section{{margin:30px 0;padding:25px;border-radius:12px;background:#f8f9fa;box-shadow:0 3px 15px rgba(0,0,0,.08)}}
.print-section-btn{{background:#0f766e;color:white;border:none;border-radius:5px;padding:8px 15px;cursor:pointer;display:flex;align-items:center;gap:5px;font-size:.9em}}
.print-section-btn:hover{{background:#115e59}}
.footer{{text-align:center;padding:30px;color:white;margin-top:40px;border-radius:15px;background:linear-gradient(135deg,#0f172a 0%,#0f766e 100%)}}
.sort-icon{{margin-left:5px;font-size:.8em;opacity:.6}}
.grouping-controls{{background:#f0fdfa;padding:12px;border-radius:8px;margin:15px 0;display:flex;flex-wrap:wrap;gap:10px;align-items:center;border-left:4px solid #0f766e}}
.grouping-controls strong{{font-weight:bold;margin-right:5px;color:#2c3e50}}
.group-select{{padding:8px 14px;border:2px solid #0f766e;border-radius:6px;background:white;color:#333;font-size:.9em;font-weight:600;cursor:pointer;min-width:240px}}
.group-select:focus{{outline:none;box-shadow:0 0 0 3px rgba(15,118,110,.15)}}
.group-btn{{background:white;border:1px solid #0f766e;color:#0f766e;padding:6px 12px;border-radius:20px;cursor:pointer;font-size:.85em;transition:all .2s}}
.group-btn:hover{{background:#0f766e;color:white}}
.stat-card{{color:white;padding:18px;border-radius:10px;text-align:center;box-shadow:0 4px 15px rgba(0,0,0,.15);transition:transform .2s}}
.stat-card:hover{{transform:translateY(-3px)}}
.stat-card .stat-value{{font-size:1.9em;font-weight:bold;margin-bottom:4px}}
.stat-card .stat-label{{font-size:.85em;opacity:.95;text-transform:uppercase;letter-spacing:.5px}}
.stats-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:15px;margin:20px 0}}
.vir-details{{margin-top:8px}}
.vir-details summary{{cursor:pointer;color:#0f766e;font-weight:600;font-size:.85em;list-style:none}}
.vir-details summary::-webkit-details-marker{{display:none}}
.vir-details summary::before{{content:'▸ ';transition:transform .2s}}
.vir-details[open] summary::before{{content:'▾ '}}
.vir-details .vir-gene-tags{{margin-top:6px;display:flex;flex-wrap:wrap;gap:4px}}
@media print{{body *{{visibility:hidden}}.tab-content.active,.tab-content.active *{{visibility:visible}}.tab-content.active{{position:absolute;left:0;top:0;width:100%;padding:20px;box-shadow:none;border-radius:0}}.print-section-btn,.tab-navigation,.dashboard-grid,.search-box,.action-buttons,.grouping-controls{{display:none !important}}}}
.mode-toggle{{display:flex;gap:8px;margin-bottom:18px}}
.mode-btn{{padding:10px 22px;border:2px solid #cbd5e1;background:white;color:#475569;border-radius:8px;font-weight:600;cursor:pointer;font-size:.95em;display:flex;align-items:center;gap:8px;transition:all .2s}}
.mode-btn:hover{{border-color:#0f766e;color:#0f766e}}
.mode-btn.active{{background:#0f766e;border-color:#0f766e;color:white}}
.compare-mode{{display:none}}
.compare-mode.active{{display:block;animation:fadeIn .3s ease}}
.compare-visuals-grid{{display:grid;grid-template-columns:180px 1fr;gap:16px;margin:20px 0;align-items:center}}
.visual-card{{background:white;border-radius:12px;padding:20px;box-shadow:0 2px 8px rgba(0,0,0,.06);border:1px solid #e2e8f0}}
.gauge-card{{display:flex;justify-content:center;align-items:center;padding:12px}}
.similarity-gauge{{width:160px;height:160px;display:block}}
.metrics-card{{display:flex;flex-direction:column;gap:18px}}
.metric-block{{display:flex;flex-direction:column;gap:6px}}
.metric-label{{font-size:.85em;font-weight:700;color:#475569;text-transform:uppercase;letter-spacing:.5px}}
.metric-bar-track{{background:#f1f5f9;height:22px;border-radius:11px;overflow:hidden;position:relative}}
.metric-bar-fill{{height:100%;border-radius:11px;transition:width .8s ease;min-width:4px}}
.metric-value{{font-size:.88em;color:#334155;font-weight:600}}
.typing-pill{{display:inline-block;padding:5px 12px;border-radius:12px;font-size:.85em;font-weight:600;border:1.5px solid;font-family:'Consolas',monospace}}
.gene-proportion-bar{{display:flex;height:12px;border-radius:6px;overflow:hidden;margin-bottom:14px;background:#f1f5f9}}
.gene-prop-segment{{height:100%;transition:width .6s ease;min-width:2px}}
.gene-prop-segment.shared{{background:#10b981}}
.gene-prop-segment.only-a{{background:#3b82f6}}
.gene-prop-segment.only-b{{background:#ec4899}}
#cluster-clusters{{display:grid;grid-template-columns:repeat(auto-fill,minmax(340px,1fr));gap:14px;margin-bottom:24px}}
.cluster-card{{background:white;border-radius:10px;padding:14px 18px;border-left:5px solid;box-shadow:0 2px 8px rgba(0,0,0,.06);transition:transform .15s}}
.cluster-card:hover{{transform:translateX(4px)}}
.cluster-header{{display:flex;align-items:center;gap:14px;margin-bottom:12px;flex-wrap:wrap}}
.cluster-badge{{color:white;padding:4px 14px;border-radius:14px;font-size:.85em;font-weight:700}}
.cluster-stats{{font-size:.9em;color:#64748b;font-weight:600}}
.cluster-samples{{display:flex;flex-wrap:wrap;gap:6px}}
.cluster-sample-pill{{background:#f1f5f9;color:#1e293b;padding:4px 12px;border-radius:12px;font-size:.85em;font-weight:600;font-family:'Consolas',monospace;border:1px solid #cbd5e1}}
.cluster-controls{{display:flex;gap:14px;align-items:flex-end;flex-wrap:wrap;margin-bottom:20px}}
.cluster-controls label{{display:flex;flex-direction:column;gap:4px}}
.cluster-controls label span{{font-size:.85em;font-weight:600;color:#475569}}
.cluster-controls select{{padding:10px 14px;border:2px solid #cbd5e1;border-radius:8px;background:white;font-size:.95em;min-width:220px}}
.heatmap-wrapper{{background:white;border-radius:12px;padding:20px;margin-top:24px;box-shadow:0 2px 8px rgba(0,0,0,.06)}}
.heatmap-wrapper h3{{margin-bottom:8px;color:#1e293b}}
.heatmap-grid{{display:grid;gap:2px;margin-top:16px;padding:4px}}
.heatmap-cell{{width:32px;height:32px;display:flex;align-items:center;justify-content:center;font-size:.7em;font-weight:700;border-radius:3px;transition:transform .15s;cursor:default;overflow:hidden}}
.heatmap-cell:hover{{transform:scale(1.15);z-index:2;box-shadow:0 2px 8px rgba(0,0,0,.2)}}
.heatmap-col-header,.heatmap-row-header{{background:transparent;color:#64748b;font-size:.75em}}
.heatmap-row-header{{justify-content:flex-start;padding-left:6px;font-family:'Consolas',monospace}}
.heatmap-col-header{{writing-mode:vertical-rl;text-orientation:mixed;height:110px;width:32px;padding:4px 0;font-family:'Consolas',monospace}}
.heatmap-header-label{{font-size:.85em}}
.heatmap-corner{{background:transparent}}
.compare-panel{{background:#f8f9fa;border-radius:12px;padding:20px;margin-bottom:24px}}
.compare-select-row{{display:flex;gap:12px;align-items:flex-end;flex-wrap:wrap;margin-bottom:16px}}
.compare-select-row label{{display:flex;flex-direction:column;gap:4px}}
.compare-select-row label span{{font-size:.85em;font-weight:600;color:#475569}}
.compare-select-row select{{padding:10px 14px;border:2px solid #cbd5e1;border-radius:8px;background:white;font-size:.95em;min-width:220px}}
.compare-select-row select:focus{{outline:none;border-color:#0f766e;box-shadow:0 0 0 3px rgba(15,118,110,.15)}}
.compare-verdict-box{{padding:16px 20px;border-radius:10px;margin-bottom:16px;display:flex;gap:12px;align-items:flex-start;font-size:.95em}}
.compare-verdict-box.danger{{background:#fef2f2;border-left:5px solid #dc2626;color:#7f1d1d}}
.compare-verdict-box.warning{{background:#fffbeb;border-left:5px solid #f59e0b;color:#78350f}}
.compare-verdict-box.info{{background:#eff6ff;border-left:5px solid #2563eb;color:#1e3a8a}}
.compare-warning{{padding:20px;background:#fef2f2;color:#7f1d1d;border-radius:8px;border-left:4px solid #dc2626}}
.compare-section{{background:white;border-radius:12px;padding:20px;margin-bottom:20px;box-shadow:0 2px 8px rgba(0,0,0,.06)}}
.compare-section h3{{margin-bottom:14px;color:#1e293b;font-size:1.15em;padding-bottom:8px;border-bottom:2px solid #e2e8f0}}
.compare-table{{display:flex;flex-direction:column;gap:2px}}
.compare-row{{display:grid;grid-template-columns:180px 1fr 1fr;gap:12px;padding:10px 14px;border-radius:6px;align-items:center;font-size:.92em}}
.compare-row.header{{background:#f1f5f9;font-weight:700;border-bottom:2px solid #cbd5e1}}
.compare-row.diff{{background:#fef2f2;border-left:3px solid #dc2626}}
.compare-row.match{{background:#f0fdf4;border-left:3px solid #16a34a}}
.compare-row .row-label{{font-weight:600;color:#475569;font-size:.88em;text-transform:uppercase;letter-spacing:.3px}}
.compare-row .row-val{{color:#1e293b;word-break:break-word}}
.compare-gene-block{{margin-bottom:24px;padding-bottom:20px;border-bottom:1px dashed #e2e8f0}}
.compare-gene-block:last-child{{border-bottom:none;margin-bottom:0;padding-bottom:0}}
.compare-gene-block h4{{margin-bottom:12px;color:#1e293b;font-size:1.02em;display:flex;align-items:center;gap:10px;flex-wrap:wrap}}
.gene-count{{font-size:.82em;font-weight:400;color:#64748b;background:#f1f5f9;padding:3px 10px;border-radius:12px}}
.gene-columns{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:14px}}
.gene-col{{background:#f8fafc;border-radius:8px;padding:12px;border:1px solid #e2e8f0}}
.gene-col-head{{font-size:.85em;font-weight:700;color:#475569;margin-bottom:8px;text-transform:uppercase;letter-spacing:.3px}}
.compare-gene{{display:inline-block;font-size:.82em;padding:3px 10px;border-radius:12px;margin:2px;font-family:'Consolas',monospace}}
.compare-gene.shared{{background:#dcfce7;color:#14532d;border:1px solid #86efac}}
.compare-gene.only-a{{background:#dbeafe;color:#1e3a8a;border:1px solid #93c5fd}}
.compare-gene.only-b{{background:#fce7f3;color:#831843;border:1px solid #f9a8d4}}
.copy-btn{{background:#006400;color:white;border:none;padding:4px 12px;border-radius:20px;cursor:pointer;font-size:.8em;margin-left:10px}}
.copy-btn:hover{{background:#228B22}}
.data-table:not(.gene-centric-table) th{{white-space:nowrap;word-break:keep-all;min-width:90px}}

.card-export{{border-left-color:var(--export-color)}}
.card-funding{{border-left-color:var(--funding-color)}}
</style>'''

    # ---------- JS ('s, renamed) ----------
    def _get_js(self, typing_json, compare_data_json, sim_data_json):
        return f'''
<script>
var sampleTyping = {typing_json};
var originalGenomeLists = {{}};
window.ENTEROSCOPE_COMPARE_DATA = {compare_data_json};
window.ENTEROSCOPE_SIM = {sim_data_json};

function escapeHtml(str) {{
    return String(str).replace(/&/g,'&amp;').replace(/</g,'&lt;')
        .replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}}
function switchTab(tabName) {{
    document.querySelectorAll('.tab-content').forEach(t=>t.classList.remove('active'));
    document.querySelectorAll('.tab-button').forEach(b=>b.classList.remove('active'));
    var c=document.getElementById(tabName+'-tab');
    var b=document.querySelector('.tab-button.'+tabName);
    if(c) c.classList.add('active');
    if(b) b.classList.add('active');
    if(event && event.currentTarget) event.currentTarget.classList.add('active');
}}
function searchTable(tableId, searchId) {{
    var input=document.getElementById(searchId); if(!input) return;
    var filter=input.value.toUpperCase();
    var table=document.getElementById(tableId); if(!table) return;
    var rows=table.tBodies[0].rows;
    for(var i=0;i<rows.length;i++){{
        var cells=rows[i].getElementsByTagName('td');
        var found=false;
        for(var j=0;j<cells.length;j++){{
            if(cells[j]&&(cells[j].textContent||'').toUpperCase().indexOf(filter)>-1){{found=true;break;}}
        }}
        rows[i].style.display=found?'':'none';
    }}
}}
function highlightGenome(tableId, searchId) {{
    var el=document.getElementById(searchId); if(!el) return;
    var filter=el.value.toUpperCase().trim();
    var table=document.getElementById(tableId); if(!table) return;
    table.querySelectorAll('.genome-tag').forEach(function(t){{
        t.classList.remove('highlight');
        if(filter&&t.textContent.toUpperCase().indexOf(filter)>-1){{
            t.classList.add('highlight');
            var d=t.closest('details');
            if(d) d.open=true;
        }}
    }});
}}
function getTypingValue(genome, groupBy) {{
    var info=sampleTyping[genome]||{{}};
    function pick(k){{return info[k]||'Not Assigned';}}
    switch(groupBy){{
        case 'MLST': return pick('MLST');
        case 'Cluster': return pick('Cluster');
        case 'Species': return pick('Species');
        case 'Status': return pick('Status');
        case 'MLST-Cluster': return pick('MLST')+' - '+pick('Cluster');
        case 'MLST-Species': return pick('MLST')+' - '+pick('Species');
        case 'Cluster-Species': return pick('Cluster')+' - '+pick('Species');
        case 'MLST-Cluster-Species': return pick('MLST')+' - '+pick('Cluster')+' - '+pick('Species');
    }}
    return 'Unknown';
}}
function groupRowGenomes(row, groupBy, originalList) {{
    var genomesCell=null;
    for(var i=0;i<row.cells.length;i++){{
        if(row.cells[i].querySelector('.genome-list')){{genomesCell=row.cells[i];break;}}
    }}
    if(!genomesCell) return;
    var genomes=originalList.slice();
    if(genomes.length===0){{genomesCell.innerHTML='<div class="genome-list">None</div>';return;}}
    var groups={{}};
    genomes.forEach(function(g){{
        var key=getTypingValue(g, groupBy);
        if(!groups[key]) groups[key]=[];
        groups[key].push(g);
    }});
    var html='<div class="genome-list">';
    for(var key in groups){{
        var tags=groups[key].map(g=>'<span class="genome-tag">'+g+'</span>').join('');
        html+='<div class="genome-group"><div class="genome-group-header">'+key+'</div><div class="genome-group-tags">'+tags+'</div></div>';
    }}
    html+='</div>';
    genomesCell.innerHTML=html;
}}
function groupGenomesByTyping(tableId, groupBy) {{
    var table=document.getElementById(tableId); if(!table) return;
    var tbody=table.tBodies[0]; if(!tbody) return;
    var rows=tbody.rows;
    for(var i=0;i<rows.length;i++){{
        var row=rows[i];
        var nameCell=row.cells[0]; if(!nameCell) continue;
        var name=nameCell.textContent.trim();
        if(!originalGenomeLists[name]){{
            var genomesCell=null;
            for(var j=0;j<row.cells.length;j++){{
                if(row.cells[j].querySelector('.genome-list')){{genomesCell=row.cells[j];break;}}
            }}
            if(genomesCell){{
                var tags=genomesCell.querySelectorAll('.genome-tag');
                originalGenomeLists[name]=Array.from(tags).map(t=>t.textContent.trim());
            }} else {{originalGenomeLists[name]=[];}}
        }}
    }}
    if(!groupBy){{resetGenomeList(tableId);return;}}
    for(var i=0;i<rows.length;i++){{
        var row=rows[i];
        var nameCell=row.cells[0]; if(!nameCell) continue;
        var name=nameCell.textContent.trim();
        groupRowGenomes(row, groupBy, originalGenomeLists[name]||[]);
    }}
}}
function resetGenomeList(tableId) {{
    var table=document.getElementById(tableId); if(!table) return;
    var tbody=table.tBodies[0]; if(!tbody) return;
    var rows=tbody.rows;
    for(var i=0;i<rows.length;i++){{
        var row=rows[i];
        var nameCell=row.cells[0]; if(!nameCell) continue;
        var name=nameCell.textContent.trim();
        var original=originalGenomeLists[name]||[];
        for(var j=0;j<row.cells.length;j++){{
            if(row.cells[j].querySelector('.genome-list')){{
                var tags=original.map(g=>'<span class="genome-tag">'+g+'</span>').join('');
                row.cells[j].innerHTML='<div class="genome-list">'+tags+'</div>';
                break;
            }}
        }}
    }}
    var sel=document.querySelector('#'+tableId)?.closest('.tab-content')?.querySelector('.group-select');
    if(sel) sel.value='';
}}
function sortTable(tableId, colIndex, type) {{
    var table=document.getElementById(tableId); if(!table) return;
    var tbody=table.tBodies[0];
    var rows=Array.from(tbody.rows);
    var asc=table.getAttribute('data-sort-dir')!=='asc';
    rows.sort(function(a,b){{
        var av=a.cells[colIndex].innerText.trim();
        var bv=b.cells[colIndex].innerText.trim();
        if(type==='number'){{
            av=parseFloat(av.replace(/,/g,''))||0;
            bv=parseFloat(bv.replace(/,/g,''))||0;
            return asc?av-bv:bv-av;
        }}
        return asc?av.localeCompare(bv):bv.localeCompare(av);
    }});
    tbody.append.apply(tbody, rows);
    table.setAttribute('data-sort-dir', asc?'asc':'desc');
}}
function filterByFamilies(tableId, prefixes) {{
    var table=document.getElementById(tableId); if(!table) return;
    var rows=table.tBodies[0].rows;
    var filter=prefixes.toUpperCase().split(',');
    for(var i=0;i<rows.length;i++){{
        var text=rows[i].textContent.toUpperCase();
        var found=false;
        for(var j=0;j<filter.length;j++){{
            if(text.indexOf(filter[j])>-1){{found=true;break;}}
        }}
        rows[i].style.display=found?'':'none';
    }}
    var box=document.getElementById('search-'+tableId); if(box) box.value='';
    var hbox=document.getElementById('highlight-'+tableId); if(hbox) hbox.value='';
}}
function printSection(id) {{
    var c=document.getElementById(id); if(!c) return;
    var w=window.open('','_blank');
    var s=document.querySelector('style');
    w.document.write('<html><head><title>Print</title>');
    if(s) w.document.write('<style>'+s.textContent+'</style>');
    w.document.write('</head><body>'+c.innerHTML+'</body></html>');
    w.document.close(); w.print();
}}
function exportTableToCSV(tableId, filename) {{
    var table=document.getElementById(tableId); if(!table) return;
    var rows=table.querySelectorAll('tr');
    var csv=[];
    for(var i=0;i<rows.length;i++){{
        var row=[], cols=rows[i].querySelectorAll('td, th');
        for(var j=0;j<cols.length;j++){{
            row.push('"'+(cols[j].innerText||'').replace(/"/g,'""')+'"');
        }}
        csv.push(row.join(','));
    }}
    var blob=new Blob([csv.join('\\n')],{{type:'text/csv'}});
    var a=document.createElement('a');
    a.download=filename; a.href=URL.createObjectURL(blob);
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
}}
// ---------- Compare ----------
function setCompareMode(mode) {{
    document.querySelectorAll('.mode-btn').forEach(b=>b.classList.toggle('active', b.dataset.mode===mode));
    document.querySelectorAll('.compare-mode').forEach(m=>m.classList.remove('active'));
    var el=document.getElementById('mode-'+mode);
    if(el) el.classList.add('active');
    if(mode==='cluster') runCluster();
}}
function similarityColor(pct) {{
    if(pct>=95) return '#059669';
    if(pct>=90) return '#10b981';
    if(pct>=80) return '#84cc16';
    if(pct>=70) return '#eab308';
    if(pct>=50) return '#f59e0b';
    if(pct>=30) return '#f97316';
    return '#dc2626';
}}
function drawGauge(pct) {{
    var c=similarityColor(pct);
    var r=60, circ=2*Math.PI*r, off=circ*(1-pct/100);
    return '<svg viewBox="0 0 160 160" class="similarity-gauge">'
        +'<circle cx="80" cy="80" r="'+r+'" fill="none" stroke="#e2e8f0" stroke-width="14"/>'
        +'<circle cx="80" cy="80" r="'+r+'" fill="none" stroke="'+c+'" stroke-width="14" '
        +'stroke-dasharray="'+circ+'" stroke-dashoffset="'+off+'" stroke-linecap="round" transform="rotate(-90 80 80)"/>'
        +'<text x="80" y="76" text-anchor="middle" font-size="28" font-weight="700" fill="'+c+'">'+pct+'%</text>'
        +'<text x="80" y="98" text-anchor="middle" font-size="11" fill="#64748b">overall</text></svg>';
}}
function typingValuePill(va, vb) {{
    var match=(va===vb);
    var color=match?'#10b981':'#dc2626';
    var bg=match?'#dcfce7':'#fee2e2';
    var icon=match?'✓':'✗';
    return '<span class="typing-pill" style="background:'+bg+';color:'+color+';border-color:'+color+';">'+icon+' '+escapeHtml(va)+'</span>';
}}
function computeSimilarity(A, B) {{
    var typingKeys=Object.keys(A.typing);
    var matches=0;
    typingKeys.forEach(function(k){{ if((A.typing[k]||'')===(B.typing[k]||'')) matches++; }});
    var typingPct=typingKeys.length?(matches/typingKeys.length)*100:0;
    var cats=['AMR','Virulence','BACMET','Plasmids'];
    var catScores=[];
    cats.forEach(function(cat){{
        var sa=new Set(A.genes[cat]||[]);
        var sb=new Set(B.genes[cat]||[]);
        var union=new Set([...sa, ...sb]);
        if(union.size===0) return;
        var shared=0;
        union.forEach(function(g){{ if(sa.has(g)&&sb.has(g)) shared++; }});
        catScores.push((shared/union.size)*100);
    }});
    var genePct=catScores.length?catScores.reduce((a,b)=>a+b,0)/catScores.length:0;
    return {{
        typing: Math.round(typingPct),
        genes: Math.round(genePct),
        overall: Math.round(typingPct*0.5+genePct*0.5),
        typingMatches: matches,
        typingTotal: typingKeys.length
    }};
}}
function runCompare() {{
    var data=window.ENTEROSCOPE_COMPARE_DATA||{{}};
    var a=document.getElementById('compare-a').value;
    var b=document.getElementById('compare-b').value;
    if(!a||!b) return;
    if(a===b){{
        document.getElementById('compare-output').innerHTML='<div class="compare-warning">Pick two different samples.</div>';
        document.getElementById('compare-visuals').innerHTML='';
        document.getElementById('compare-verdict').style.display='none';
        return;
    }}
    if(!data[a]||!data[b]){{document.getElementById('compare-output').innerHTML='<div class="compare-warning">Sample data not found.</div>';return;}}
    var A=data[a], B=data[b];
    var sim=computeSimilarity(A,B);
    var visualsHtml='<div class="compare-visuals-grid">'
        +'<div class="visual-card gauge-card">'+drawGauge(sim.overall)+'</div>'
        +'<div class="visual-card metrics-card">'
        +'<div class="metric-block"><div class="metric-label">Typing match</div>'
        +'<div class="metric-bar-track"><div class="metric-bar-fill" style="width:'+sim.typing+'%;background:'+similarityColor(sim.typing)+';"></div></div>'
        +'<div class="metric-value">'+sim.typingMatches+'/'+sim.typingTotal+' fields ('+sim.typing+'%)</div></div>'
        +'<div class="metric-block"><div class="metric-label">Gene content match</div>'
        +'<div class="metric-bar-track"><div class="metric-bar-fill" style="width:'+sim.genes+'%;background:'+similarityColor(sim.genes)+';"></div></div>'
        +'<div class="metric-value">'+sim.genes+'% Jaccard similarity</div></div></div></div>';
    document.getElementById('compare-visuals').innerHTML=visualsHtml;
    var typingKeys=Object.keys(A.typing);
    var typingRows='';
    typingKeys.forEach(function(k){{
        var va=A.typing[k]||'Not Assigned';
        var vb=B.typing[k]||'Not Assigned';
        var diff=va!==vb;
        typingRows+='<div class="compare-row '+(diff?'diff':'match')+'">'
            +'<span class="row-label">'+k+'</span>'
            +'<span class="row-val">'+typingValuePill(va,vb)+'</span>'
            +'<span class="row-val">'+typingValuePill(vb,va)+'</span></div>';
    }});
    var geneCategories=['AMR','Virulence','BACMET','Plasmids'];
    var geneHtml='';
    geneCategories.forEach(function(cat){{
        var ga=new Set(A.genes[cat]||[]);
        var gb=new Set(B.genes[cat]||[]);
        var union=new Set([...ga,...gb]);
        if(union.size===0) return;
        var shared=[], onlyA=[], onlyB=[];
        union.forEach(function(g){{
            if(ga.has(g)&&gb.has(g)) shared.push(g);
            else if(ga.has(g)) onlyA.push(g);
            else onlyB.push(g);
        }});
        var total=union.size;
        var sharedPct=(shared.length/total*100);
        var aPct=(onlyA.length/total*100);
        var bPct=(onlyB.length/total*100);
        geneHtml+='<div class="compare-gene-block"><h4>'+cat+' <span class="gene-count">'
            +shared.length+' shared · '+onlyA.length+' only A · '+onlyB.length+' only B ('+sharedPct.toFixed(0)+'% match)</span></h4>'
            +'<div class="gene-proportion-bar">'
            +'<div class="gene-prop-segment shared" style="width:'+sharedPct+'%;"></div>'
            +'<div class="gene-prop-segment only-a" style="width:'+aPct+'%;"></div>'
            +'<div class="gene-prop-segment only-b" style="width:'+bPct+'%;"></div></div>'
            +'<div class="gene-columns">'
            +'<div class="gene-col"><div class="gene-col-head">Shared ('+shared.length+')</div>'+(shared.map(g=>'<span class="compare-gene shared">'+escapeHtml(g)+'</span>').join('')||'<em>None</em>')+'</div>'
            +'<div class="gene-col"><div class="gene-col-head">Only in A ('+onlyA.length+')</div>'+(onlyA.map(g=>'<span class="compare-gene only-a">'+escapeHtml(g)+'</span>').join('')||'<em>None</em>')+'</div>'
            +'<div class="gene-col"><div class="gene-col-head">Only in B ('+onlyB.length+')</div>'+(onlyB.map(g=>'<span class="compare-gene only-b">'+escapeHtml(g)+'</span>').join('')||'<em>None</em>')+'</div>'
            +'</div></div>';
    }});
    var verdict=document.getElementById('compare-verdict');
    if(sim.overall>=95){{
        verdict.innerHTML='<div class="compare-verdict-box danger"><strong>Near-identical profile ('+sim.overall+'%)</strong> — likely same strain, possible transmission pair or duplicate.</div>';
    }} else if(sim.overall>=85){{
        verdict.innerHTML='<div class="compare-verdict-box warning"><strong>High similarity ('+sim.overall+'%)</strong> — very likely same clonal lineage with minor differences.</div>';
    }} else if(sim.overall>=60){{
        verdict.innerHTML='<div class="compare-verdict-box warning"><strong>Moderate similarity ('+sim.overall+'%)</strong> — related lineage, not a recent transmission pair.</div>';
    }} else {{
        verdict.innerHTML='<div class="compare-verdict-box info"><strong>Low similarity ('+sim.overall+'%)</strong> — distinct lineages.</div>';
    }}
    verdict.style.display='block';
    var tableHtml='<div class="compare-section"><h3>🧬 Typing Profile</h3><div class="compare-table">'
        +'<div class="compare-row header"><span class="row-label">Field</span>'
        +'<span class="row-val"><strong>'+escapeHtml(a)+'</strong></span>'
        +'<span class="row-val"><strong>'+escapeHtml(b)+'</strong></span></div>'
        +typingRows+'</div></div>';
    document.getElementById('compare-output').innerHTML=tableHtml
        +'<div class="compare-section"><h3>💊 Gene Content</h3>'
        +(geneHtml||'<p><em>No gene data available for these samples.</em></p>')+'</div>';
}}
function swapCompare() {{
    var a=document.getElementById('compare-a'), b=document.getElementById('compare-b');
    var t=a.value; a.value=b.value; b.value=t;
    runCompare();
}}
function resetCompare() {{
    var sel=document.getElementById('compare-a'); if(!sel) return;
    if(sel.options.length>=2){{
        document.getElementById('compare-a').value=sel.options[0].value;
        document.getElementById('compare-b').value=sel.options[1].value;
    }}
    document.getElementById('compare-output').innerHTML='';
    document.getElementById('compare-visuals').innerHTML='';
    document.getElementById('compare-verdict').style.display='none';
}}
// ---------- Cluster ----------
function getPrecomputedSim(i, j) {{
    if(i===j) return 100;
    if(i>j){{var t=i;i=j;j=t;}}
    var sim=window.ENTEROSCOPE_SIM;
    if(!sim||!sim.flat) return 0;
    var n=sim.n;
    return sim.flat[i*n-i*(i+1)/2+(j-i-1)];
}}
function runCluster() {{
    var simData=window.ENTEROSCOPE_SIM;
    if(!simData||!simData.samples||simData.samples.length<2){{
        var el=document.getElementById('cluster-heatmap');
        if(el) el.innerHTML='<div class="compare-warning">Need at least two samples.</div>';
        return;
    }}
    var samples=simData.samples, n=simData.n;
    var thresholdEl=document.getElementById('cluster-threshold');
    var threshold=thresholdEl?parseInt(thresholdEl.value):90;
    var parent={{}};
    for(var i=0;i<n;i++) parent[i]=i;
    function find(x){{while(parent[x]!==x){{parent[x]=parent[parent[x]];x=parent[x];}}return x;}}
    function union(a,b){{var ra=find(a),rb=find(b);if(ra!==rb) parent[ra]=rb;}}
    for(var i=0;i<n;i++) for(var j=i+1;j<n;j++) if(getPrecomputedSim(i,j)>=threshold) union(i,j);
    var groups={{}};
    for(var k=0;k<n;k++){{var r=find(k);if(!groups[r]) groups[r]=[];groups[r].push(samples[k]);}}
    var clusters=Object.values(groups).filter(g=>g.length>=2);
    clusters.sort(function(a,b){{return b.length-a.length;}});
    var clusterHtml='';
    if(clusters.length===0){{
        clusterHtml='<div class="compare-warning">No clusters at ≥'+threshold+'% similarity.</div>';
    }} else {{
        clusters.forEach(function(cluster, idx){{
            var sum=0, cnt=0;
            for(var a=0;a<cluster.length;a++){{
                for(var b=a+1;b<cluster.length;b++){{
                    var ia=samples.indexOf(cluster[a]), ib=samples.indexOf(cluster[b]);
                    sum+=getPrecomputedSim(ia,ib); cnt++;
                }}
            }}
            var mean=cnt?(sum/cnt).toFixed(1):'100';
            var color=similarityColor(parseFloat(mean));
            clusterHtml+='<div class="cluster-card" style="border-left-color:'+color+';"><div class="cluster-header">'
                +'<span class="cluster-badge" style="background:'+color+';">Cluster '+(idx+1)+'</span>'
                +'<span class="cluster-stats">'+cluster.length+' samples · mean '+mean+'% similar</span></div>'
                +'<div class="cluster-samples">'+cluster.map(s=>'<span class="cluster-sample-pill">'+escapeHtml(s)+'</span>').join('')+'</div></div>';
        }});
    }}
    document.getElementById('cluster-clusters').innerHTML=clusterHtml;
    renderHeatmapDOM(samples, n);
    var summary=document.getElementById('cluster-summary');
    if(summary) summary.textContent=clusters.length+' cluster(s) at ≥'+threshold+'% ('+n+' samples)';
}}
function renderHeatmapDOM(samples, n) {{
    var rowLabelWidth=220, cellSize=28;
    var html='<div class="heatmap-wrapper"><h3>🔷 Pairwise Similarity Matrix</h3>'
        +'<p style="font-size:0.9em;color:#64748b;margin-bottom:12px;">Hover any cell or label for the full sample name.</p>'
        +'<div style="overflow-x:auto;padding-bottom:10px;"><div class="heatmap-grid" style="grid-template-columns: '
        +rowLabelWidth+'px repeat('+n+', '+cellSize+'px);">';
    html+='<div class="heatmap-cell heatmap-corner"></div>';
    samples.forEach(function(s){{
        html+='<div class="heatmap-cell heatmap-col-header" title="'+escapeHtml(s)+'"><span class="heatmap-header-label">'+escapeHtml(s)+'</span></div>';
    }});
    samples.forEach(function(s1,i){{
        html+='<div class="heatmap-cell heatmap-row-header" style="justify-content:flex-start;padding-left:8px;width:'+rowLabelWidth+'px;" title="'+escapeHtml(s1)+'"><span class="heatmap-header-label">'+escapeHtml(s1)+'</span></div>';
        samples.forEach(function(s2,j){{
            var pct=(i===j)?100:getPrecomputedSim(i,j);
            var color=(i===j)?'#1e293b':similarityColor(pct);
            var text=(i===j)?'—':Math.round(pct);
            html+='<div class="heatmap-cell" style="background:'+color+';color:white;" title="'+escapeHtml(s1)+' vs '+escapeHtml(s2)+': '+pct+'%">'+text+'</div>';
        }});
    }});
    html+='</div></div></div>';
    document.getElementById('cluster-heatmap').innerHTML=html;
}}
document.addEventListener('DOMContentLoaded', function(){{
    var hash=window.location.hash.substring(1);
    var target=hash?document.querySelector('.tab-button.'+hash):document.querySelector('.tab-button');
    if(target) target.click();
    document.querySelectorAll('.data-table').forEach(function(table){{
        var headers=table.querySelectorAll('th');
        headers.forEach(function(h, idx){{
            var type=h.getAttribute('data-sort')||'string';
            h.style.cursor='pointer';
            h.addEventListener('click', function(){{sortTable(table.id, idx, type);}});
            var icon=document.createElement('span');
            icon.className='sort-icon'; icon.innerHTML='⇅';
            h.appendChild(icon);
        }});
    }});
}});

document.querySelectorAll('.copy-btn[data-citation]').forEach(function(b){{
  b.addEventListener('click', function(){{
    var c = this.getAttribute('data-citation') || '';
    var self = this;
    navigator.clipboard.writeText(c).then(function(){{
      var t = self.innerHTML;
      self.innerHTML = '✓ Copied!';
      setTimeout(function(){{self.innerHTML = t;}}, 2000);
    }});
  }});
}});
</script>'''

    # ---------- 14 tab sections ----------
    def _sec_summary(self, d):
        samples = d['samples']
        total = len(samples)
        n_st = len(d['patterns'].get('mlst_distribution', {}))
        n_cluster = len(d['patterns'].get('cluster_distribution', {}))
        n_species = len(d['patterns'].get('species_distribution', {}))
        n_amr = sum(len(g) for g in d['gene_centric'].get('amr_databases', {}).values())
        n_vir = sum(len(g) for g in d['gene_centric'].get('virulence_databases', {}).values())
        n_mge = sum(1 for s in samples.values() if s.get('mge'))
        n_qc = sum(1 for s in samples.values() if s.get('qc'))

        gc = d['gene_centric']
        db_dashboard = ''
        if gc.get('amr_databases'):
            db_dashboard += '<h3>\U0001f48a AMR Databases</h3>' + self._database_cards(gc['amr_databases'])
        if gc.get('virulence_databases'):
            db_dashboard += '<h3>\U0001f9a0 Virulence Databases</h3>' + self._database_cards(gc['virulence_databases'])
        if gc.get('bacmet_databases'):
            db_dashboard += '<h3>\U0001f9ea BACMET Databases</h3>' + self._database_cards(gc['bacmet_databases'])
        if gc.get('plasmid_databases'):
            db_dashboard += '<h3>\U0001f50c Plasmid Databases</h3>' + self._database_cards(gc['plasmid_databases'])

        return f"""
        {self._alert('info', f'<div><h3>\U0001f4ca ENTEROSCOPE Gene-Centric Analysis</h3>'
            f'<p>This report analyses <strong>{total}</strong> <em>Enterobacter cloacae complex</em> genomes using a <strong>gene-centric approach</strong>: each resistance or virulence gene is displayed with <strong>all genomes</strong> that carry it.</p>'
            f'<p>Includes MLST, hsp60 cluster (Sutton + Wu), FastANI species confirmation, mobileOG MGE profiling, and full AMR / Virulence / BACMET / Plasmid gene breakdowns.</p></div>')}
        <h3><i class="fas fa-chart-bar"></i> Key Statistics</h3>
        <div class="scrollable-table"><table class="data-table">
            <thead><tr><th>Metric</th><th>Count</th><th>Details</th></tr></thead>
            <tbody>
                <tr><td>Total Samples Analysed</td><td><strong>{total}</strong></td><td>Complete genomic analysis</td></tr>
                <tr><td>Unique STs</td><td><strong>{n_st}</strong></td><td>MLST sequence types</td></tr>
                <tr><td>Unique hsp60 Clusters</td><td><strong>{n_cluster}</strong></td><td>ECC cluster assignment</td></tr>
                <tr><td>Species Detected</td><td><strong>{n_species}</strong></td><td>FastANI top-hit species</td></tr>
                <tr><td>AMR Genes</td><td><strong>{n_amr}</strong></td><td>Across all AMR databases</td></tr>
                <tr><td>Virulence Genes</td><td><strong>{n_vir}</strong></td><td>VFDB</td></tr>
                <tr><td>Samples with MGE Profile</td><td><strong>{n_mge}</strong></td><td>mobileOG-db hits</td></tr>
                <tr><td>Samples with QC Data</td><td><strong>{n_qc}</strong></td><td>FastANI + biopython</td></tr>
            </tbody></table></div>
        {db_dashboard}"""
    def _sec_sample_overview(self, d):
        samples = d['samples']
        rows = ''
        for sid, s in sorted(samples.items()):
            t = s.get('typing', {})
            vir = s.get('virulence', [])
            vir_html = '<em style="color:#94a3b8;">None</em>'
            if vir:
                tags = ''.join(f'<span class="genome-tag">{esc(g)}</span>' for g in vir)
                vir_html = (f'<details class="vir-details"><summary>{len(vir)} virulence genes'
                            f'</summary><div class="vir-gene-tags">{tags}</div></details>')
            rows += f"""<tr>
                <td><strong>{esc(sid)}</strong></td>
                <td>{esc(t.get('MLST', NOT_ASSIGNED))}</td>
                <td>{esc(t.get('Cluster', NOT_ASSIGNED))}</td>
                <td>{esc(t.get('Sutton', NOT_ASSIGNED))}</td>
                <td>{esc(t.get('Wu', NOT_ASSIGNED))}</td>
                <td>{esc(t.get('Status', NOT_ASSIGNED))}</td>
                <td>{esc(t.get('N50', NOT_ASSIGNED))}</td>
                <td>{vir_html}</td>
                <td>{esc(t.get('MGE_hits', NOT_ASSIGNED))}</td>
            </tr>"""
        return f"""
        {self._filter_buttons('sample-overview', {})}
        {self._search_pair('sample-overview', 'Search sample overview...')}
        <div class="master-scrollable-container">
        <table id="sample-overview" class="data-table">
            <thead><tr>
                <th data-sort="string">Sample</th>
                <th data-sort="string">MLST</th>
                <th data-sort="string">Cluster</th>
                <th data-sort="string">Sutton et al.</th>
                <th data-sort="string">Wu et al.</th>
                <th data-sort="string">Status</th>
                <th data-sort="number">N50</th>
                <th data-sort="string">Virulence</th>
                <th data-sort="number">MobileOG Hits</th>
            </tr></thead>
            <tbody>{rows}</tbody>
        </table></div>"""
    def _sec_qc(self, d):
        samples = d['samples']
        n = len([s for s in samples.values() if s.get('qc')])
        if not n:
            return self._alert('warning', 'No FastQC summary data available.')

        def to_num(v):
            try:
                return float(str(v).replace(',', '').replace('%', ''))
            except (ValueError, TypeError):
                return 0

        total_seq = sum(to_num(s['qc'].get('Total Sequences', 0))
                        for s in samples.values() if s.get('qc'))
        total_bases = sum(to_num(s['qc'].get('Total Bases', 0))
                          for s in samples.values() if s.get('qc'))
        total_warn = sum(to_num(s['qc'].get('Warnings', 0))
                         for s in samples.values() if s.get('qc'))
        ecc_confirmed = sum(1 for s in samples.values() if s.get('qc')
                            and str(s['qc'].get('ecc_confirmed', '')).strip().lower() == 'yes')

        cards = (f'<div class="stats-grid">'
                 f'{self._stat_card(n, "Samples", TAB_COLORS["qc"])}'
                 f'{self._stat_card(int(total_seq), "Total Sequences", TAB_COLORS["qc"])}'
                 f'{self._stat_card(int(total_bases), "Total Bases", TAB_COLORS["qc"])}'
                 f'{self._stat_card(int(total_warn), "Total Warnings", "#dc2626")}'
                 f'{self._stat_card(ecc_confirmed, "ECC Confirmed", "#059669")}'
                 f'</div>')

        cols = []
        for s in samples.values():
            if s.get('qc'):
                for k in s['qc'].keys():
                    if k not in cols:
                        cols.append(k)
        preferred = ['N50', 'N75', 'N90', 'Total Length', 'Total Sequences',
                     'GC Content (%)', 'AT Content (%)', 'Median Length',
                     'Mean Length', 'Longest Sequence', 'Shortest Sequence',
                     'Ambiguous Bases (%)', 'Sequences with Ns', 'Max N-run',
                     'Homopolymers', 'Max Homopolymer', 'Duplicate Sequences',
                     'Short Sequences (<100 bp)', 'Long Sequences (>1M bp)',
                     'File Size (MB)', 'Warnings', 'ANI (%)', 'species',
                     'ecc_confirmed']
        ordered = [c for c in preferred if c in cols] + [c for c in cols if c not in preferred]

        header = '<th data-sort="string">Sample</th>' + ''.join(
            f'<th data-sort="string">{esc(c)}</th>' for c in ordered)
        rows = ''
        for sid, s in sorted(samples.items()):
            qc = s.get('qc', {})
            if not qc:
                continue
            cells = f'<td><strong>{esc(sid)}</strong></td>'
            for c in ordered:
                cells += f'<td>{esc(qc.get(c, NOT_ASSIGNED))}</td>'
            rows += f'<tr>{cells}</tr>'

        return f"""
        {cards}
        {self._alert('info', '<strong>Note:</strong> Species column shows best fastANI match and ECC confirmation. Samples that explicitly failed the species check are not listed here.')}
        {self._filter_buttons('qc-table', {})}
        {self._search_single('qc-table', 'Search QC...')}
        <div class="master-scrollable-container">
        <table id="qc-table" class="data-table">
            <thead><tr>{header}</tr></thead>
            <tbody>{rows}</tbody>
        </table></div>"""
    def _sec_mlst(self, d):
        samples = d['samples']
        n = len([s for s in samples.values() if s.get('mlst')])
        if not n:
            return self._alert('warning', 'No MLST summary data available.')
        st_dist = defaultdict(list)
        passed = failed = 0
        loci_cols = d.get('mlst_loci', [])
        for sid, s in samples.items():
            st = s.get('typing', {}).get('MLST', NOT_ASSIGNED)
            status = s.get('mlst', {}).get('status', NOT_ASSIGNED)
            if status == 'Pass':
                passed += 1
            elif status == 'Failed':
                failed += 1
            if st and st != NOT_ASSIGNED:
                st_dist[st].append(sid)
        unique_sts = len(st_dist)

        cards = (f'<div class="stats-grid">'
                 f'{self._stat_card(n, "Samples", TAB_COLORS["mlst"])}'
                 f'{self._stat_card(passed, "Passed", "#059669")}'
                 f'{self._stat_card(failed, "Failed", "#dc2626")}'
                 f'{self._stat_card(unique_sts, "Unique STs", TAB_COLORS["mlst"])}'
                 f'{self._stat_card(len(loci_cols), "MLST Loci", TAB_COLORS["mlst"])}'
                 f'</div>')

        rows = ''
        for sid, s in sorted(samples.items()):
            mlst = s.get('mlst', {})
            if not mlst:
                continue
            cells = f'<td><strong>{esc(sid)}</strong></td>'
            cells += f'<td>{esc(mlst.get("ST", NOT_ASSIGNED))}</td>'
            cells += f'<td>{esc(mlst.get("status", NOT_ASSIGNED))}</td>'
            cells += f'<td>{esc(mlst.get("allele_profile", ""))}</td>'
            for loci in loci_cols:
                cells += f'<td>{esc(mlst.get(loci, ""))}</td>'
            rows += f'<tr>{cells}</tr>'

        loci_headers = ''.join(f'<th data-sort="string">{esc(l)}</th>' for l in loci_cols)
        per_sample = f"""
        <h3>📋 Per-Sample MLST Results</h3>
        {self._filter_buttons('mlst-per-sample', {})}
        {self._search_single('mlst-per-sample', 'Search MLST...')}
        <div class="master-scrollable-container">
        <table id="mlst-per-sample" class="data-table">
            <thead><tr>
                <th data-sort="string">Sample</th>
                <th data-sort="string">ST</th>
                <th data-sort="string">Status</th>
                <th data-sort="string">Allele Profile</th>
                {loci_headers}
            </tr></thead>
            <tbody>{rows}</tbody>
        </table></div>"""

        return cards + self._combo_table('mlst-dist', 'ST Distribution', dict(st_dist)) + per_sample
    def _sec_hsp60(self, d):
        samples = d['samples']
        n = len([s for s in samples.values() if s.get('hsp60')])
        if not n:
            return self._alert('warning', 'No hsp60 summary data available.')
        cluster_dist = defaultdict(list)
        status_dist = defaultdict(list)
        sutton_dist = defaultdict(list)
        wu_dist = defaultdict(list)
        pass_n = review_n = fail_n = 0
        for sid, s in samples.items():
            h = s.get('hsp60', {})
            if not h:
                continue
            st = h.get('status', NOT_ASSIGNED)
            cl = h.get('cluster', NOT_ASSIGNED)
            su = h.get('sutton', NOT_ASSIGNED)
            wu = h.get('wu', NOT_ASSIGNED)
            if st == 'Pass':
                pass_n += 1
            elif st == 'Review':
                review_n += 1
            elif st == 'Failed':
                fail_n += 1
            if cl and cl != NOT_ASSIGNED:
                cluster_dist[cl].append(sid)
            if st and st != NOT_ASSIGNED:
                status_dist[st].append(sid)
            if su and su != NOT_ASSIGNED:
                sutton_dist[su].append(sid)
            if wu and wu != NOT_ASSIGNED:
                wu_dist[wu].append(sid)

        cards = (f'<div class="stats-grid">'
                 f'{self._stat_card(n, "Samples", TAB_COLORS["hsp60"])}'
                 f'{self._stat_card(pass_n, "Pass", "#059669")}'
                 f'{self._stat_card(review_n, "Review", "#d97706")}'
                 f'{self._stat_card(fail_n, "Failed", "#dc2626")}'
                 f'{self._stat_card(len(cluster_dist), "Unique Clusters", TAB_COLORS["hsp60"])}'
                 f'</div>')

        rows = ''
        for sid, s in sorted(samples.items()):
            h = s.get('hsp60', {})
            if not h:
                continue
            rows += f"""<tr>
                <td><strong>{esc(sid)}</strong></td>
                <td>{esc(h.get('status', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('cluster', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('sutton', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('wu', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('identity', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('assembly', NOT_ASSIGNED))}</td>
                <td>{esc(h.get('contigs', NOT_ASSIGNED))}</td>
            </tr>"""
        per_sample = f"""
        <h3>📋 Per-Sample hsp60 Results</h3>
        {self._filter_buttons('hsp60-per-sample', {})}
        {self._search_single('hsp60-per-sample', 'Search hsp60...')}
        <div class="master-scrollable-container">
        <table id="hsp60-per-sample" class="data-table">
            <thead><tr>
                <th data-sort="string">Sample</th><th data-sort="string">Status</th>
                <th data-sort="string">Cluster</th><th data-sort="string">Sutton et al.</th>
                <th data-sort="string">Wu et al.</th><th data-sort="number">% Identity</th>
                <th data-sort="string">Assembly</th><th data-sort="number">Contigs</th>
            </tr></thead>
            <tbody>{rows}</tbody>
        </table></div>"""

        return (cards
                + self._combo_table('hsp60-cluster', 'Cluster Distribution', dict(cluster_dist))
                + self._combo_table('hsp60-status', 'Status Distribution', dict(status_dist))
                + self._combo_table('hsp60-sutton', 'Sutton et al. Distribution', dict(sutton_dist))
                + self._combo_table('hsp60-wu', 'Wu et al. Distribution', dict(wu_dist))
                + per_sample)
    def _sec_mge(self, d):
        """MGE tab — stat cards, Biology explainer cards, category totals, table."""
        samples = d['samples']
        mge_samples = [s for s in samples.values() if s.get('mge')]
        if not mge_samples:
            return self._alert('warning', 'No MGE summary data available.')
        n = len(mge_samples)

        def to_int(v, default=0):
            try:
                return int(str(v).replace(',', ''))
            except (ValueError, TypeError):
                return default

        total_hits = sum(to_int(s['mge'].get('status_hits', 0)) for s in mge_samples)
        with_hits = sum(1 for s in mge_samples if to_int(s['mge'].get('status_hits', 0)) > 0)
        failed = sum(1 for s in mge_samples
                     if str(s['mge'].get('status_hits', '')).strip() == 'Failed')
        without = max(0, n - with_hits - failed)
        key_markers = sum(to_int(s['mge'].get('Key MGE', 0)) for s in mge_samples)
        ecc_markers = sum(to_int(s['mge'].get('ECC markers', 0)) for s in mge_samples)
        runtime = d.get('mge_runtime', '')

        cards = f"""<div class="stats-grid">
            {self._stat_card(n, 'Total Samples', TAB_COLORS["mge"])}
            {self._stat_card(with_hits, 'With mobileOG Hits', '#059669')}
            {self._stat_card(without, 'Without mobileOG Hits', '#64748b')}
            {self._stat_card(failed, 'Failed Samples', '#dc2626')}
            {self._stat_card(total_hits, 'Total mobileOG Hits', TAB_COLORS["mge"])}
            {self._stat_card(key_markers, 'Key MGE Markers', TAB_COLORS["mge"])}
            {self._stat_card(ecc_markers, 'ECC-associated Markers', TAB_COLORS["mge"])}
            {self._stat_card(runtime or '\u2014', 'Runtime', TAB_COLORS["mge"])}
        </div>"""

        cat_cols = set()
        for s in mge_samples:
            for k, v in s['mge'].items():
                if k != 'status_hits' and isinstance(v, (int, float)):
                    cat_cols.add(k)
        cat_order = ['Integr.', 'Transfer', 'Stab.', 'Phage', 'Repl.',
                     'IS-assoc.', 'ICE-assoc.', 'Plasmid-assoc.',
                     'Phage-assoc.', 'Key MGE', 'ECC markers']
        ordered = [c for c in cat_order if c in cat_cols] + sorted(cat_cols - set(cat_order))

        bio_cards = self._biology_cards(ordered)

        header = '<th data-sort="string">Sample</th><th data-sort="number">Status / Hits</th>'
        for c in ordered:
            header += f'<th data-sort="number">{esc(c)}</th>'
        rows = ''
        for sid, s in sorted(samples.items()):
            m = s.get('mge', {})
            if not m:
                continue
            cells = f'<td><strong>{esc(sid)}</strong></td>'
            cells += f'<td>{esc(m.get("status_hits", "0"))}</td>'
            for c in ordered:
                cells += f'<td>{esc(m.get(c, 0))}</td>'
            rows += f'<tr>{cells}</tr>'

        cat_summary = ''
        if ordered:
            cat_cards = ''
            for c in ordered:
                cat_total = sum(to_int(s['mge'].get(c, 0)) for s in mge_samples)
                cat_cards += self._stat_card(cat_total, c, TAB_COLORS["mge"])
            cat_summary = f'<h3>\U0001f4ca Category Totals</h3><div class="stats-grid">{cat_cards}</div>'

        note = d.get('mge_note', '')
        note_html = (self._alert('info',
            f'<div><strong>Interpretation note:</strong> {esc(note)}</div>')
            if note else '')

        return f"""
        {cards}
        {note_html}
        {bio_cards}
        {cat_summary}
        {self._filter_buttons('mge-table', {})}
        {self._search_single('mge-table', 'Search MGE...')}
        <div class="master-scrollable-container">
        <table id="mge-table" class="data-table">
            <thead><tr>{header}</tr></thead>
            <tbody>{rows}</tbody>
        </table></div>"""

    def _sec_gene_db(self, d, gene_centric_key, tab_color, families_key, extra_alert=''):
        """Combined gene-centric view across every database for one category.
        Matches  v3.1.0: no per-DB cards, no stat cards."""
        gc = d['gene_centric'].get(gene_centric_key, {})
        total = len(d['samples'])
        if not gc:
            return self._alert('warning', 'No data for this database.')

        combined = []
        for db, genes in gc.items():
            for g in genes:
                g_copy = dict(g)
                if not g_copy.get('database'):
                    g_copy['database'] = db.upper()
                combined.append(g_copy)
        combined.sort(key=lambda x: x['count'], reverse=True)

        all_filters = {}
        if families_key and families_key in GENE_FAMILIES:
            all_filters = dict(GENE_FAMILIES[families_key])

        table_id = f'{gene_centric_key}-combined'
        rows = self._gene_table_rows(combined, total)
        return f"""
        {extra_alert}
        {self._filter_buttons(table_id, all_filters)}
        {self._grouping_dropdown(table_id)}
        {self._search_pair(table_id, f'Search {gene_centric_key} gene OR database...')}
        <div class="master-scrollable-container">
            <table id="{table_id}" class="data-table">
                <thead><tr>
                    <th data-sort="string">Gene</th>
                    <th data-sort="string">Database</th>
                    <th data-sort="number">Count</th>
                    <th data-sort="number">%</th>
                    <th data-sort="string">Genomes (scrollable)</th>
                </tr></thead>
                <tbody>{rows}</tbody>
            </table>
        </div>"""

    def _sec_amr(self, d):
        """AMR gene-centric view. No stat cards, no per-DB summary cards —
        matches  v3.1.0 (removes the white space above the table)."""
        gc = d['gene_centric'].get('amr_databases', {})
        if not gc:
            return self._alert('warning', 'No AMR gene data available.')
        total = len(d['samples'])

        combined = []
        for db, genes in gc.items():
            for g in genes:
                g_copy = dict(g)
                if not g_copy.get('database'):
                    g_copy['database'] = db.upper() if db != 'amrfinder' else 'AMRfinder'
                combined.append(g_copy)
        combined.sort(key=lambda x: x['count'], reverse=True)

        all_filters = {}
        for db in gc.keys():
            label = db.upper() if db != 'amrfinder' else 'AMRfinder'
            all_filters[f'DB: {label}'] = [label]
        all_filters.update(GENE_FAMILIES['amr'])

        rows = self._gene_table_rows(combined, total)
        return f"""
        {self._filter_buttons('amr-combined', all_filters)}
        {self._grouping_dropdown('amr-combined')}
        {self._search_pair('amr-combined', 'Search gene OR database...')}
        <div class="master-scrollable-container">
            <table id="amr-combined" class="data-table">
                <thead><tr>
                    <th data-sort="string">Gene</th>
                    <th data-sort="string">Database</th>
                    <th data-sort="number">Count</th>
                    <th data-sort="number">%</th>
                    <th data-sort="string">Genomes (scrollable)</th>
                </tr></thead>
                <tbody>{rows}</tbody>
            </table>
        </div>"""

    def _sec_virulence(self, d):
        return self._sec_gene_db(d, 'virulence_databases', TAB_COLORS['virulence'], 'vfdb')

    def _sec_bacmet(self, d):
        return self._sec_gene_db(d, 'bacmet_databases', TAB_COLORS['bacmet'], 'bacmet2')

    def _sec_plasmids(self, d):
        return self._sec_gene_db(d, 'plasmid_databases', TAB_COLORS['plasmids'], 'plasmidfinder')

    def _sec_patterns(self, d):
        P = d['patterns']
        html = '<h3>📊 Typing Distribution</h3>'
        for field, key in [('MLST', 'mlst_distribution'),
                           ('hsp60 Cluster', 'cluster_distribution'),
                           ('Sutton et al.', 'sutton_distribution'),
                           ('Wu et al.', 'wu_distribution'),
                           ('Species', 'species_distribution'),
                           ('hsp60 Status', 'status_distribution')]:
            dist = P.get(key, {})
            if not dist:
                continue
            rows = ''
            total = sum(dist.values())
            for val, cnt in sorted(dist.items(), key=lambda x: -x[1]):
                pct = (cnt / total * 100) if total else 0
                rows += f'<tr><td><strong>{esc(val)}</strong></td><td>{cnt}</td><td>{pct:.1f}%</td></tr>'
            tid = f'pat-{key}'
            html += f'''
            <h4>{esc(field)}</h4>
            <div class="master-scrollable-container"><table id="{tid}" class="data-table">
                <thead><tr><th data-sort="string">{esc(field)}</th><th data-sort="number">Count</th><th data-sort="number">%</th></tr></thead>
                <tbody>{rows}</tbody>
            </table></div>'''

        for key, title in [
            ('mlst_cluster', 'MLST – Cluster'),
            ('mlst_species', 'MLST – Species'),
            ('cluster_species', 'Cluster – Species'),
            ('mlst_cluster_species', 'MLST – Cluster – Species'),
        ]:
            combo = P.get(key, {})
            if combo:
                html += self._combo_table(f'pat-{key}', title, combo)
        return html

    def _sec_compare(self, d):
        samples = sorted(d['samples'].keys())
        if len(samples) < 2:
            return self._alert('warning', 'Need at least 2 samples for comparison.')
        opts = ''.join(f'<option value="{esc(s)}">{esc(s)}</option>' for s in samples)
        return f'''
        <div class="mode-toggle">
            <button class="mode-btn active" data-mode="pair" onclick="setCompareMode('pair')">
                <i class="fas fa-exchange-alt"></i> Pair Compare</button>
            <button class="mode-btn" data-mode="cluster" onclick="setCompareMode('cluster')">
                <i class="fas fa-project-diagram"></i> Cluster Mode</button>
        </div>
        <div id="mode-pair" class="compare-mode active">
            <div class="compare-panel">
                <div class="compare-select-row">
                    <label><span>Sample A</span><select id="compare-a">{opts}</select></label>
                    <label><span>Sample B</span><select id="compare-b">{opts}</select></label>
                    <button class="action-btn btn-primary" onclick="runCompare()">
                        <i class="fas fa-balance-scale"></i> Compare</button>
                    <button class="action-btn btn-secondary" onclick="swapCompare()">
                        <i class="fas fa-exchange-alt"></i> Swap</button>
                    <button class="action-btn btn-light" onclick="resetCompare()">
                        <i class="fas fa-undo"></i> Reset</button>
                </div>
            </div>
            <div id="compare-verdict" style="display:none;"></div>
            <div id="compare-visuals"></div>
            <div id="compare-output"></div>
        </div>
        <div id="mode-cluster" class="compare-mode">
            <div class="cluster-controls">
                <label><span>Similarity threshold</span>
                    <select id="cluster-threshold">
                        <option value="100">100% (identical)</option>
                        <option value="95">≥ 95%</option>
                        <option value="90" selected>≥ 90%</option>
                        <option value="80">≥ 80%</option>
                        <option value="70">≥ 70%</option>
                    </select></label>
                <button class="action-btn btn-primary" onclick="runCluster()">
                    <i class="fas fa-play"></i> Run clustering</button>
            </div>
            <p id="cluster-summary" class="note"></p>
            <div id="cluster-clusters"></div>
            <div id="cluster-heatmap"></div>
        </div>'''

    def _sec_calltoaction(self, d):
        return '''
        <div class="alert-box alert-info">
            <i class="fas fa-globe fa-2x"></i>
            <div>
                <h3>The Global Burden of AMR and Our Call to Action</h3>
                <p>Antimicrobial resistance (AMR) is one of the top global public health threats, with an estimated <strong>1.27 million direct deaths annually</strong>. <em>Enterobacter cloacae complex</em> is an emerging contributor — bloodstream infections, ICU pneumonia, urinary tract infections, all increasingly difficult to treat because carbapenem-resistant ECC is now widespread.</p>
                <p>We developed <strong>EnteroScope</strong> to empower researchers and clinicians — especially in low-resource settings — to analyse their own sequencing data without extensive bioinformatics expertise.</p>
            </div>
        </div>
        <div style="background:#e8f5e9;padding:20px;border-radius:12px;margin:20px 0;">
            <h3><i class="fas fa-bacterium"></i> ESCAPE AMR – Our Ongoing Project (ESKAPE Pathogens)</h3>
            <p><strong>EnteroScope</strong> is one module of a larger initiative called <strong>ESCAPE AMR</strong> (formerly ESKAPE). We target the notorious <strong>ESKAPE pathogens</strong>:</p>
            <ul>
                <li><strong>E</strong>nterococcus faecium</li>
                <li><strong>S</strong>taphylococcus aureus</li>
                <li><strong>K</strong>lebsiella pneumoniae</li>
                <li><strong>A</strong>cinetobacter baumannii</li>
                <li><strong>P</strong>seudomonas aeruginosa</li>
                <li><strong>E</strong>nterobacter species</li>
            </ul>
            <p>These bacteria "escape" the effects of antibiotics — hence the name. But we believe the name is also a global call to action:</p>
            <div style="background:#fff3e0;padding:15px;border-radius:8px;margin:15px 0;">
                <p><strong>🔹 E</strong>veryone must join forces — researchers, clinicians, policymakers, and citizens.<br>
                <strong>🔹 S</strong>mart surveillance is our first line of defence. No more guessing — we need genomic data.<br>
                <strong>🔹 K</strong>nowledge must be shared openly. No paywalls, no closed silos.<br>
                <strong>🔹 A</strong>frica bears a heavy AMR burden, but African solutions are already emerging.<br>
                <strong>🔹 P</strong>revention is cheaper than cure. Let's stop resistant infections before they spread.<br>
                <strong>🔹 E</strong>very day we delay, more lives are at stake. The time to act is now, not tomorrow.</p>
            </div>
            <p><i class="fas fa-laugh-squint"></i> <strong>"We didn't choose the name ESKAPE because it sounds cool (though it does). We chose it because it reminds us every single day: we must ESCAPE the AMR crisis — together, urgently, and with the best science we have."</strong><br>— Brown Beckley, lead developer (who secretly hopes this pun makes you smile, not roll your eyes 😉)</p>
        </div>
        <div style="text-align:center;margin:40px 0;">
            <i class="fas fa-star" style="font-size:3em;color:#ffc107;"></i>
            <h3>🤝 We Invite You to Contribute!</h3>
            <p><strong>If you find this tool useful, please:</strong></p>
            <div class="action-buttons" style="justify-content:center;">
                <a href="https://github.com/bbeckley-hub/enteroscope" target="_blank" class="action-btn btn-primary" style="text-decoration:none;"><i class="fab fa-github"></i> ⭐ Star us on GitHub</a>
                <a href="mailto:brownbeckley94@gmail.com" class="action-btn btn-success" style="text-decoration:none;"><i class="fas fa-envelope"></i> Contact the team</a>
                <a href="https://github.com/bbeckley-hub/enteroscope/issues" target="_blank" class="action-btn btn-warning" style="text-decoration:none;"><i class="fas fa-bug"></i> Report issues</a>
            </div>
            <p style="margin-top:20px;"><i class="fas fa-chalkboard-user"></i> <strong>We welcome collaborations</strong> to adapt this tool for other pathogens and to improve AMR surveillance in Africa and beyond.</p>
            <p><i class="fas fa-hand-holding-heart"></i> If you are a funder or organisation interested in supporting the <strong>ESCAPE AMR</strong> project, please reach out. Together we can build a free, open-source ecosystem for genomic surveillance of all ESKAPE pathogens.</p>
        </div>
        <div style="background:#f8f9fa;padding:15px;border-radius:8px;">
            <i class="fas fa-quote-left"></i> "AMR is a silent pandemic, but we have the tools to fight it — if we share them, if we teach each other, and if we act with urgency. Let's escape the era of untreatable infections."<br>
            <strong>— The ESCAPE AMR Team, University of Ghana Medical School</strong>
        </div>'''


    def _sec_aiguide(self, d):
        return '''
        <div class="alert-box alert-info">
            <i class="fas fa-robot fa-2x"></i>
            <div>
                <h3>🤖 AI Assistant Guide – Unleash the Power of AI for ECC Surveillance</h3>
                <p>Use large language models (LLMs) like <strong>ChatGPT, Claude, or Gemini</strong> to interact with your <em>Enterobacter cloacae complex</em> (ECC) dataset — turning static reports into dynamic conversations.</p>
            </div>
        </div>
        <div style="margin:20px 0;">
            <div class="database-section">
                <h4><i class="fas fa-brain"></i> Why Use AI for Genomic Data Analysis?</h4>
                <ul>
                    <li><strong>Pattern recognition</strong> — spot epidemiological trends, clone associations, co-occurrence networks.</li>
                    <li><strong>Natural-language queries</strong> — ask in plain English, get instant answers without writing code.</li>
                    <li><strong>Hypothesis generation</strong> — uncover unexpected correlations that merit experimental follow-up.</li>
                    <li><strong>Literature synthesis</strong> — connect findings with published resistance mechanisms and clinical guidelines.</li>
                </ul>
                <p><span style="background:#fff3cd;padding:2px 8px;border-radius:4px;"><i class="fas fa-lightbulb"></i> <strong>Scientific note:</strong> AI is <em>pattern-finding</em>, not <em>causal-inferring</em>. Use it to suggest, then verify with wet-lab or clinical correlation.</span></p>
            </div>
            <div class="database-section">
                <h4><i class="fas fa-upload"></i> How to Feed This Report to AI</h4>
                <ol>
                    <li><strong>Upload the JSON file</strong> — <code>enteroscope_data.json</code> (from the Export tab) contains all structured data. Upload to ChatGPT (Advanced Data Analysis), Claude, or Gemini. <em>Best for quantitative queries.</em></li>
                    <li><strong>Upload the HTML report</strong> — modern AI tools parse HTML tables. Upload the <code>.html</code> file directly. <em>Great for visual context.</em></li>
                    <li><strong>Copy-paste specific tables</strong> — if you only need a quick insight, paste a table into chat. <em>Instant, no file upload needed.</em></li>
                </ol>
                <p style="margin-top:10px;background:#e8f5e9;padding:10px;border-radius:5px;">
                    <i class="fas fa-info-circle"></i> <strong>Pro tip:</strong> tell the AI: <em>"You are a bioinformatician analysing Enterobacter cloacae complex genomes. The attached data contains MLST, hsp60 cluster typing, species confirmation by fastANI, AMR, virulence, BACMET, plasmid, and MGE information. Answer my questions with references to the data."</em>
                </p>
            </div>
            <div class="database-section">
                <h4><i class="fas fa-chart-line"></i> Scientifically Relevant Questions to Ask</h4>
                <div style="display:grid;grid-template-columns:1fr 1fr;gap:10px;">
                    <div style="background:#f8f9fa;padding:10px;border-radius:8px;">
                        <strong>🧬 Epidemiology &amp; Clonality</strong>
                        <ul style="margin-top:5px;font-size:.9em;">
                            <li>What are the most common MLST sequence types in this dataset?</li>
                            <li>Which hsp60 clusters are dominant, and how do they relate to MLST?</li>
                            <li>Which species (by fastANI) are represented, and are any misidentified?</li>
                            <li>Are there any ST–cluster–species combinations with &gt;2 isolates?</li>
                            <li>Which clones carry the most resistance genes?</li>
                        </ul>
                    </div>
                    <div style="background:#f8f9fa;padding:10px;border-radius:8px;">
                        <strong>💊 Antimicrobial Resistance</strong>
                        <ul style="margin-top:5px;font-size:.9em;">
                            <li>How many samples carry carbapenemase genes (blaKPC, blaNDM, blaVIM, blaIMP, blaOXA-48)?</li>
                            <li>Are there any samples with combined carbapenemase + ESBL (blaCTX-M, blaSHV, blaTEM) genes?</li>
                            <li>Which AmpC genes (blaACT, blaDHA, blaCMH) are present?</li>
                            <li>What is the distribution of quinolone resistance genes (qnr, oqxAB)?</li>
                            <li>Do any samples have combined β-lactam + aminoglycoside resistance?</li>
                        </ul>
                    </div>
                    <div style="background:#f8f9fa;padding:10px;border-radius:8px;">
                        <strong>🦠 Virulence &amp; Pathogenicity</strong>
                        <ul style="margin-top:5px;font-size:.9em;">
                            <li>Which samples carry T6SS genes (hcp, vgrG, clpV, tss)? Are they associated with specific STs or clusters?</li>
                            <li>Are flagellar (flg, fli) and chemotaxis (che) genes uniformly distributed?</li>
                            <li>Which fimbrial (fim) and curli (csg) genes are most prevalent?</li>
                            <li>Is there a correlation between iron uptake (ent, fep, iro) and AMR?</li>
                            <li>Do any isolates carry both AcrAB efflux and carbapenemase genes?</li>
                        </ul>
                    </div>
                    <div style="background:#f8f9fa;padding:10px;border-radius:8px;">
                        <strong>🧪 MGE &amp; Biocides</strong>
                        <ul style="margin-top:5px;font-size:.9em;">
                            <li>Which isolates have the highest mobileOG hit counts?</li>
                            <li>Are plasmid replicons (IncF, IncL/M, IncA, IncN) associated with specific AMR profiles?</li>
                            <li>Which samples carry qac genes (disinfectant resistance)?</li>
                            <li>Is mer (mercury) resistance linked to specific STs?</li>
                            <li>Which isolates show evidence of recent horizontal gene transfer?</li>
                        </ul>
                    </div>
                </div>
            </div>
            <div class="database-section">
                <h4><i class="fas fa-balance-scale"></i> Scientific Rigour &amp; Ethical AI Use</h4>
                <ul>
                    <li><strong>AI is your co-pilot, not the pilot.</strong> Interpret AI-generated insights in the context of local epidemiology, clinical guidelines, and lab validation.</li>
                    <li><strong>Verify, verify, verify.</strong> Cross-check critical calls with primary literature, genome browsers, or secondary tools.</li>
                    <li><strong>No patient-identifiable data.</strong> Only upload aggregated, de-identified genomic data.</li>
                    <li><strong>Transparency in publications.</strong> Mention AI-assisted pattern discovery in methods, followed by manual curation.</li>
                    <li><strong>AI hallucination is real.</strong> If the AI confidently tells you that <em>blaKPC</em> is found in <em>E. coli</em> or that T6SS causes toothache — <strong>don't believe it</strong>. Treat every AI statement as a hypothesis.</li>
                </ul>
            </div>
            <div class="database-section" style="background:#fff3cd;border-left:6px solid #ffc107;">
                <h4><i class="fas fa-smile-wink"></i> A (Mostly Serious) AI Survival Guide</h4>
                <ul>
                    <li><strong>If the AI says "I don't know"</strong> — trust it. It's being honest.</li>
                    <li><strong>If the AI says "It is widely known"</strong> — ask for a reference. It may have made it up.</li>
                    <li><strong>If the AI offers a completely novel evolutionary theory</strong> — check if your coffee is spiked.</li>
                    <li><strong>Remember:</strong> AI won't take your job — but a microbiologist who knows how to use AI might! Learn it, use it, and always keep a healthy dose of scepticism. 😉</li>
                </ul>
            </div>
        </div>'''


    def _sec_citation(self, d):
        palette = [
            '#e11d48', '#dc2626', '#ea580c', '#d97706', '#ca8a04', '#65a30d',
            '#16a34a', '#059669', '#0d9488', '#0891b2', '#0284c7', '#2563eb',
            '#4f46e5', '#7c3aed', '#9333ea', '#c026d3', '#db2777', '#be123c',
            '#f43f5e', '#0ea5e9', '#8b5cf6', '#f97316', '#10b981', '#facc15',
        ]

        main_citations = [
            ('EnteroScope',
             'Beckley, B. EnteroScope: a gene-centric computational pipeline for rapid surveillance and genotyping of <em>Enterobacter cloacae complex</em>. <em>GitHub</em>. 2026.',
             'https://github.com/bbeckley-hub/enteroscope'),
        ]

        deps_citations = [
            ('MLST',
             'Seemann T. MLST: Scan contig files against PubMLST typing schemes. GitHub. 2018.',
             'https://github.com/tseemann/mlst'),
            ('PubMLST / BIGSdb',
             'Jolley KA, Bray JE, Maiden MCJ. Open-access bacterial population genomics: BIGSdb software, the PubMLST.org website and their applications. <em>Wellcome Open Res</em>. 2018;3:124.',
             'https://doi.org/10.12688/wellcomeopenres.14826.1'),
            ('hsp60 Typing (Sutton)',
             'Sutton G, Brinkac L, Clarke TH, Fouts DE. <em>Enterobacter hormaechei</em> subsp. <em>steigerwaltii</em> and <em>E. hormaechei</em> subsp. <em>hoffmannii</em>: two new subspecies and reclassification of <em>Enterobacter cloacae</em> complex species. <em>Int J Syst Evol Microbiol</em>. 2018;68:1102-1110.',
             'https://doi.org/10.12688/f1000research.14566.2'),
            ('hsp60 Typing (Wu)',
             'Wu W, Feng Y, Zong Z. Precise species identification for <em>Enterobacter cloacae</em> complex: a genome-based study. <em>mSystems</em>. 2020;5:e00583-20.',
             'https://doi.org/10.1128/mSystems.00527-20'),
            ('fastANI',
             'Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT, Aluru S. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. <em>Nat Commun</em>. 2018;9(1):5114.',
             'https://doi.org/10.1038/s41467-018-07641-9'),
            ('AMRFinderPlus',
             'Feldgarden M, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. <em>Sci Rep</em>. 2021;11(1):12728.',
             'https://doi.org/10.1038/s41598-021-91456-0'),
            ('ABRicate',
             'Seemann T. ABRicate: mass screening of contigs for antibiotic resistance genes. GitHub. 2024.',
             'https://github.com/tseemann/abricate'),
            ('CARD',
             'McArthur AG, et al. The comprehensive antibiotic resistance database. <em>Antimicrob Agents Chemother</em>. 2013;57(7):3348-57.',
             'https://doi.org/10.1128/AAC.00419-13'),
            ('ResFinder',
             'Florensa AF, et al. ResFinder – an open online resource for identification of antimicrobial resistance genes in next-generation sequencing data and prediction of phenotypes from genotypes. <em>Microb Genom</em>. 2022;8(1):000748.',
             'https://doi.org/10.1099/mgen.0.000748'),
            ('VFDB',
             'Chen L, et al. VFDB 2012 update: toward the genetic diversity and molecular evolution of bacterial virulence factors. <em>Nucleic Acids Res</em>. 2012;40(Database issue):D641-5.',
             'https://doi.org/10.1093/nar/gkr989'),
            ('PlasmidFinder',
             'Carattoli A, et al. In silico detection and typing of plasmids using PlasmidFinder and plasmid multilocus sequence typing. <em>Antimicrob Agents Chemother</em>. 2014;58(7):3895-903.',
             'https://doi.org/10.1128/AAC.02412-14'),
            ('BacMet',
             'Pal C, et al. BacMet: antibacterial biocide and metal resistance genes database. <em>Nucleic Acids Res</em>. 2014;42(Database issue):D737-43.',
             'https://doi.org/10.1093/nar/gkt1252'),
            ('MEGARes',
             'Doster E, et al. MEGARes 2.0: a database for classification of antimicrobial drug, biocide and metal resistance determinants in metagenomic sequence data. <em>Nucleic Acids Res</em>. 2020;48(D1):D561-D569.',
             'https://doi.org/10.1093/nar/gkz1010'),
            ('ARG-ANNOT',
             'Gupta SK, et al. ARG-ANNOT, a new bioinformatic tool to discover antibiotic resistance genes in bacterial genomes. <em>Antimicrob Agents Chemother</em>. 2014;58(1):212-20.',
             'https://doi.org/10.1128/AAC.01310-13'),
            ('mobileOG-db',
             'Brown CL, et al. mobileOG-db: a Manually Curated Database of Protein Families Mediating the Life Cycle of Bacterial Mobile Genetic Elements. <em>Appl Environ Microbiol</em>. 2022;88(18):e00991-22.',
             'https://doi.org/10.1128/aem.00991-22'),
            ('Prodigal',
             'Hyatt D, et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. <em>BMC Bioinformatics</em>. 2010;11:119.',
             'https://doi.org/10.1186/1471-2105-11-119'),
            ('DIAMOND',
             'Buchfink B, Xie C, Huson DH. Fast and sensitive protein alignment using DIAMOND. <em>Nat Methods</em>. 2015;12:59-60.',
             'https://doi.org/10.1038/nmeth.3176'),
            ('Biopython',
             'Cock PJ, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. <em>Bioinformatics</em>. 2009;25(11):1422-3.',
             'https://doi.org/10.1093/bioinformatics/btp163'),
        ]

        def render_list(items, start_idx=0):
            html = ''
            for i, (name, text, url) in enumerate(items):
                color = palette[(start_idx + i) % len(palette)]
                plain = re.sub(r'<[^>]+>', '', name + ' – ' + text)
                copy_payload = plain.replace('"', '&quot;')
                link_btn = ''
                if url:
                    link_btn = (
                        '<a class="citation-link" href="' + url + '" target="_blank" '
                        'rel="noopener noreferrer" style="background:' + color + ';">'
                        '🔗 Open ↗</a>'
                    )
                html += (
                    '<li class="citation-item" style="border-left:4px solid ' + color + ';">'
                    '<div class="citation-body">'
                    '<div class="citation-line">'
                    '<strong class="citation-name" style="color:' + color + ';">' + name + '</strong>'
                    '<span class="citation-text"> – ' + text + '</span>'
                    '</div>'
                    '<div class="citation-actions">'
                    + link_btn +
                    '<button class="copy-btn" data-citation="' + copy_payload + '">📋 Copy</button>'
                    '</div></div></li>'
                )
            return html

        main_html = render_list(main_citations, start_idx=0)
        deps_html = render_list(deps_citations, start_idx=1)

        return (
            '<style>'
            '.citation-item{background:#fafbfc;border-radius:6px;margin-bottom:10px;padding:12px 14px;list-style:none;transition:box-shadow .2s,transform .2s;box-shadow:0 1px 3px rgba(0,0,0,.05);}'
            '.citation-item:hover{box-shadow:0 4px 12px rgba(0,0,0,.10);transform:translateX(2px);}'
            '.citation-body{display:flex;flex-direction:column;gap:8px;font-size:.92em;line-height:1.55;}'
            '.citation-line{display:block;}'
            '.citation-name{font-size:1em;font-weight:700;}'
            '.citation-text{color:#333;}'
            '.citation-actions{display:flex;gap:8px;flex-wrap:wrap;align-items:center;}'
            '.citation-link{display:inline-flex;align-items:center;gap:4px;padding:4px 14px;border-radius:16px;font-size:.82em;font-weight:600;color:white;text-decoration:none;transition:opacity .2s,transform .2s;}'
            '.citation-link:hover{opacity:.88;transform:translateY(-1px);}'
            '.citation-actions .copy-btn{background:#6b7280;color:white;border:none;padding:4px 14px;border-radius:16px;cursor:pointer;font-size:.82em;font-weight:600;transition:background .2s;}'
            '.citation-actions .copy-btn:hover{background:#4b5563;}'
            '</style>'
            '<div class="alert-box alert-info">'
            '<i class="fas fa-quote-right fa-2x"></i>'
            '<div>'
            '<h3>📚 How to Cite EnteroScope and Its Dependencies</h3>'
            '<p>If you use EnteroScope in your research, please cite the main tool and the relevant third-party tools and databases. Each entry below is colour-coded and links directly to its DOI or source repository.</p>'
            '</div></div>'
            '<div class="accordion">'
            '<div class="accordion-item">'
            '<div class="accordion-header"><span>📄 From the ESKAPE AMR Platform</span><i class="fas fa-chevron-down"></i></div>'
            '<div class="accordion-content" style="display:block;"><ul style="padding-left:0;margin:0;">' + main_html + '</ul></div>'
            '</div>'
            '<div class="accordion-item">'
            '<div class="accordion-header"><span>🔧 Key Databases &amp; Methods</span><i class="fas fa-chevron-down"></i></div>'
            '<div class="accordion-content" style="display:block;"><ul style="padding-left:0;margin:0;">' + deps_html + '</ul></div>'
            '</div></div>'
            '<div class="alert-box alert-success" style="margin-top:20px;">'
            '<i class="fas fa-hand-peace"></i><div>'
            '<strong>Suggested acknowledgement:</strong><br>'
            '"Genomic analysis was performed using EnteroScope [Beckley, 2026], which integrates MLST [Seemann, 2018] using the PubMLST database [Jolley et al., 2018], hsp60 typing [Sutton et al., 2018; Wu et al., 2020], fastANI [Jain et al., 2018], ABRicate [Seemann, 2018], and AMRFinderPlus [Feldgarden et al., 2021] for comprehensive <em>Enterobacter cloacae complex</em> characterization. Antimicrobial resistance genes were identified using the CARD [McArthur et al., 2013], ResFinder [Florensa et al., 2022], MEGARes [Doster et al., 2020], and ARG-ANNOT [Gupta et al., 2014] databases. For biocide and heavy metal resistance genes, BacMet [Pal et al., 2014] was used. Virulence and plasmid screening were performed with ABRicate using the VFDB [Chen et al., 2012] and PlasmidFinder [Carattoli et al., 2014] databases. Mobile genetic element profiling used mobileOG-db [Brown et al., 2022], Prodigal [Hyatt et al., 2010], and DIAMOND [Buchfink et al., 2015]. FASTA QC was performed using Biopython [Cock et al., 2009]."'
            '</div></div>'
        )
    def _sec_funding(self, d):
        return '''
        <div class="alert-box alert-info">
            <i class="fas fa-coffee fa-2x"></i>
            <div>
                <h3>☕ Funding &amp; Support – Keeping the Lights On (with code and caffeine)</h3>
                <p>EnteroScope is an <strong>independent, unfunded project</strong> born out of passion for genomic surveillance and AMR research at the University of Ghana Medical School.</p>
                <p>No grants, no sponsors, no institutional backing — just a laptop, a lot of coffee, and a burning desire to help researchers fight antimicrobial resistance.</p>
            </div>
        </div>
        <div class="alert-box alert-warning">
            <i class="fas fa-heart fa-2x"></i>
            <div>
                <h3>💡 How You Can Help (Without Opening Your Wallet)</h3>
                <ul>
                    <li><strong>⭐ Star us on GitHub</strong> – It takes two seconds and makes us feel like rockstars.</li>
                    <li><strong>🐛 Report bugs</strong> – If something breaks, let us know. We'll fix it with joy.</li>
                    <li><strong>💡 Suggest features</strong> – Have an idea? We're all ears (and we actually implement them).</li>
                    <li><strong>🧬 Share your data</strong> – If you've used EnteroScope and want to collaborate, we'd love to hear your story.</li>
                    <li><strong>📢 Spread the word</strong> – Tell your colleagues, tweet about it, or mention it in your next Zoom call.</li>
                    <li><strong>👋 Say hello!</strong> – Just drop an email to <strong>brownbeckley94@gmail.com</strong>. It makes our day.</li>
                </ul>
                <p><i class="fas fa-microbe"></i> <strong>Fun fact:</strong> This project runs on 100% volunteer tears, 0% grant money. But we're not bitter — we're just caffeinated.</p>
            </div>
        </div>
        <div class="alert-box alert-success">
            <i class="fas fa-hand-holding-heart"></i>
            <div>
                <h3>🤝 Contribute to the ESKAPE AMR Platform</h3>
                <p>We also maintain pipelines for other ESKAPE pathogens (, AcinetoScope, Kleboscope, Pseudoscope, etc.). If you're a developer, bioinformatician, or just someone who loves clean code and bacteria, we welcome pull requests, issues, documentation improvements, and ideas for new databases.</p>
                <p>Visit our GitHub: <a href="https://github.com/bbeckley-hub" target="_blank">https://github.com/bbeckley-hub</a> — star, fork, and let's fight AMR together!</p>
                <p><strong>Brown Beckley</strong> — <i class="fas fa-envelope"></i> brownbeckley94@gmail.com</p>
                <p><i class="fas fa-laugh-beam"></i> <strong>P.S.</strong> If you ever meet Brown in person, buy him a coffee. He'll probably talk your ear off about hsp60 clusters, but it's worth it.</p>
            </div>
        </div>'''

    def _sec_export(self, d):
        import json as _json
        payload = {
            'metadata': d.get('metadata', {}),
            'samples': d.get('samples', {}),
            'patterns': d.get('patterns', {}),
            'gene_centric': d.get('gene_centric', {}),
            'mge_note': d.get('mge_note', ''),
            'mge_runtime': d.get('mge_runtime', ''),
            'mlst_loci': d.get('mlst_loci', []),
        }
        data_json = _json.dumps(payload, default=str, ensure_ascii=False).replace('<', chr(92) + 'u003c')

        exports = [
            ('sample-overview', 'Sample Overview CSV', 'fa-table', 'sample_overview.csv'),
            ('amr-combined', 'AMR Genes CSV', 'fa-biohazard', 'amr_genes.csv'),
            ('virulence_databases-combined', 'Virulence Genes CSV', 'fa-virus', 'virulence_genes.csv'),
            ('bacmet_databases-combined', 'BACMET Genes CSV', 'fa-flask', 'bacmet_genes.csv'),
            ('plasmid_databases-combined', 'Plasmid Replicons CSV', 'fa-plug', 'plasmid_replicons.csv'),
            ('mlst-per-sample', 'MLST CSV', 'fa-code-branch', 'mlst.csv'),
            ('hsp60-per-sample', 'hsp60 CSV', 'fa-dna', 'hsp60.csv'),
            ('qc-table', 'FASTA QC CSV', 'fa-chart-line', 'fasta_qc.csv'),
            ('mge-table', 'MGE Profile CSV', 'fa-mobile-alt', 'mge_profile.csv'),
        ]
        cards = ''
        for tid, label, icon, fname in exports:
            cards += (
                '<div class="dashboard-card card-export" '
                'onclick="exportTableToCSV(\'' + tid + '\', \'' + fname + '\')">'
                '<i class="fas ' + icon + ' fa-2x" style="color:#9E9E9E;"></i>'
                '<div class="card-label">' + label + '</div></div>'
            )
        cards += (
            '<div class="dashboard-card card-export" '
            'onclick="downloadEnteroscopeJSON()">'
            '<i class="fas fa-file-code fa-2x" style="color:#9E9E9E;"></i>'
            '<div class="card-label">Complete JSON Data</div></div>'
        )

        return (
            '<div class="alert-box alert-info">'
            '<i class="fas fa-download fa-2x"></i>'
            '<div><h3>📥 Export Data</h3>'
            '<p>Download any table as CSV, or the full dataset as JSON.</p>'
            '</div></div>'
            '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));'
            'gap:20px;margin-top:20px;">' + cards + '</div>'
            '<script type="application/json" id="enteroscope-export-data">'
            + data_json +
            '</script>'
            '<script>'
            'function downloadEnteroscopeJSON() {'
            'var el = document.getElementById("enteroscope-export-data");'
            'if (!el) { alert("Export data not found"); return; }'
            'var blob = new Blob([el.textContent], {type: "application/json"});'
            'var a = document.createElement("a");'
            'a.download = "enteroscope_data.json";'
            'a.href = URL.createObjectURL(blob);'
            'document.body.appendChild(a); a.click(); document.body.removeChild(a);'
            '}'
            '</script>'
        )

    def generate(self, d, output_dir: Path) -> Path:
        samples = d['samples']

        # typing for grouping
        typing_js = {}
        for sid, s in samples.items():
            t = s.get('typing', {})
            typing_js[sid] = {
                'MLST': t.get('MLST', 'Not Assigned'),
                'Cluster': t.get('Cluster', 'Not Assigned'),
                'Species': t.get('Species', 'Not Assigned'),
                'Status': t.get('Status', 'Not Assigned'),
            }

        # compare data
        compare_data = {}
        for sid, s in samples.items():
            t = s.get('typing', {})
            abr = s.get('abricate', {})
            amr_genes = []
            for db in AMR_ABRICATE_DBS + ['amrfinder']:
                if db in abr:
                    amr_genes.extend(abr[db])
            vir_genes = list(abr.get('vfdb', []))
            bacmet_genes = list(abr.get('bacmet2', []))
            plasmid_genes = list(abr.get('plasmidfinder', []))
            compare_data[sid] = {
                'typing': {
                    'MLST': t.get('MLST', 'Not Assigned'),
                    'Cluster': t.get('Cluster', 'Not Assigned'),
                    'Sutton': t.get('Sutton', 'Not Assigned'),
                    'Wu': t.get('Wu', 'Not Assigned'),
                    'Species': t.get('Species', 'Not Assigned'),
                    'Status': t.get('Status', 'Not Assigned'),
                },
                'genes': {
                    'AMR': sorted(set(amr_genes)),
                    'Virulence': sorted(set(vir_genes)),
                    'BACMET': sorted(set(bacmet_genes)),
                    'Plasmids': sorted(set(plasmid_genes)),
                },
            }

        # similarity matrix
        sample_ids = sorted(samples.keys())
        n = len(sample_ids)

        def sim(A, B):
            tk = list(A['typing'].keys())
            m = sum(1 for k in tk if A['typing'].get(k) == B['typing'].get(k))
            tp = (m / len(tk) * 100) if tk else 0
            scores = []
            for cat in ['AMR', 'Virulence', 'BACMET', 'Plasmids']:
                sa = set(A['genes'].get(cat, []))
                sb = set(B['genes'].get(cat, []))
                u = sa | sb
                if not u:
                    continue
                scores.append(len(sa & sb) / len(u) * 100)
            gp = sum(scores) / len(scores) if scores else 0
            return round(tp * 0.5 + gp * 0.5)

        flat = []
        for i in range(n):
            for j in range(i + 1, n):
                flat.append(sim(compare_data[sample_ids[i]],
                                compare_data[sample_ids[j]]))
        sim_data = {'n': n, 'samples': sample_ids, 'flat': flat}

        css = self._get_css()
        js = self._get_js(json.dumps(typing_js),
                          json.dumps(compare_data),
                          json.dumps(sim_data))

        tabs = [
            ('summary', 'Summary', 'chart-pie'),
            ('sample_overview', 'Sample Overview', 'list-alt'),
            ('qc', 'QC', 'chart-line'),
            ('mlst', 'MLST', 'code-branch'),
            ('hsp60', 'hsp60', 'dna'),
            ('mge', 'MGE', 'mobile-alt'),
            ('amr', 'AMR', 'biohazard'),
            ('virulence', 'Virulence', 'virus'),
            ('bacmet', 'BACMET', 'flask'),
            ('plasmids', 'Plasmids', 'plug'),
            ('patterns', 'Patterns', 'project-diagram'),
            ('compare', 'Compare', 'balance-scale'),
            ('aiguide', 'AI Guide', 'robot'),
            ('calltoaction', 'Call to Action', 'globe'),
            ('citation', 'Citation', 'book'),
            ('funding', 'Funding', 'coffee'),
    ('export', 'Export', 'download'),
        ]

        nav = ''.join(f'<button class="tab-button {tid}{" active" if i==0 else ""}" onclick="switchTab(\'{tid}\')">'
                      f'<i class="fas fa-{icon}"></i> {title}</button>'
                      for i, (tid, title, icon) in enumerate(tabs))

        section_methods = {
            'summary': self._sec_summary,
            'sample_overview': self._sec_sample_overview,
            'qc': self._sec_qc,
            'mlst': self._sec_mlst,
            'hsp60': self._sec_hsp60,
            'mge': self._sec_mge,
            'amr': self._sec_amr,
            'virulence': self._sec_virulence,
            'bacmet': self._sec_bacmet,
            'plasmids': self._sec_plasmids,
            'patterns': self._sec_patterns,
            'compare': self._sec_compare,
            'aiguide': self._sec_aiguide,
            'calltoaction': self._sec_calltoaction,
            'citation': self._sec_citation,
            'funding': self._sec_funding,
    'export': self._sec_export,
        }

        tabs_html = ''
        for i, (tid, title, icon) in enumerate(tabs):
            active = ' active' if i == 0 else ''
            color = TAB_COLORS.get(tid, '#0f766e')
            content = section_methods[tid](d)
            tabs_html += f'''
            <div id="{tid}-tab" class="tab-content{active}">
                <h2 class="section-header {tid}-header" style="border-color:{color};">
                    <span><i class="fas fa-{icon}"></i> {title}</span>
                    <button class="print-section-btn" onclick="printSection('{tid}-tab')">
                        <i class="fas fa-print"></i> Print</button>
                </h2>
                {content}
            </div>'''

        n_st = len(d['patterns'].get('mlst_distribution', {}))
        n_cluster = len(d['patterns'].get('cluster_distribution', {}))
        n_amr = sum(len(g) for g in d['gene_centric'].get('amr_databases', {}).values())
        n_vir = sum(len(g) for g in d['gene_centric'].get('virulence_databases', {}).values())
        n_mge = sum(1 for s in samples.values() if s.get('mge'))

        dash = f'''
        <div class="dashboard-grid">
            <div class="dashboard-card card-summary" onclick="switchTab('summary')">
                <div class="card-number">{len(samples)}</div>
                <div class="card-label">Samples</div></div>
            <div class="dashboard-card card-mlst" onclick="switchTab('mlst')">
                <div class="card-number">{n_st}</div>
                <div class="card-label">Unique STs</div></div>
            <div class="dashboard-card card-hsp60" onclick="switchTab('hsp60')">
                <div class="card-number">{n_cluster}</div>
                <div class="card-label">hsp60 Clusters</div></div>
            <div class="dashboard-card card-amr" onclick="switchTab('amr')">
                <div class="card-number">{n_amr}</div>
                <div class="card-label">AMR Genes</div></div>
            <div class="dashboard-card card-virulence" onclick="switchTab('virulence')">
                <div class="card-number">{n_vir}</div>
                <div class="card-label">Virulence Genes</div></div>
            <div class="dashboard-card card-mge" onclick="switchTab('mge')">
                <div class="card-number">{n_mge}</div>
                <div class="card-label">MGE Profiles</div></div>
            <div class="dashboard-card card-qc" onclick="switchTab('qc')">
                <div class="card-number">{len(samples)}</div>
                <div class="card-label">QC Passed</div></div>
            <div class="dashboard-card card-patterns" onclick="switchTab('patterns')">
                <div class="card-number">{len(d['patterns'].get('mlst_cluster', {}))}</div>
                <div class="card-label">MLST+Cluster Combos</div></div>
        </div>'''

        html_content = f'''<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>ENTEROSCOPE Gene-Centric Report</title>
    <link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/font-awesome/6.4.0/css/all.min.css">
    {css}
    {js}
</head>
<body>
<div class="container">
    <div class="main-header">
        <h1><i class="fas fa-dna"></i> ENTEROSCOPE Gene-Centric Analysis Report</h1>
        <p>Enterobacter cloacae complex — full typing + gene-centric breakdown</p>
        <div class="metadata-bar">
            <div class="metadata-item"><i class="fas fa-calendar"></i><span>Generated: {d['metadata']['analysis_date']}</span></div>
            <div class="metadata-item"><i class="fas fa-database"></i><span>Samples: {len(samples)}</span></div>
            <div class="metadata-item"><i class="fas fa-code-branch"></i><span>Tool: ENTEROSCOPE Gene-Centric v1.0</span></div>
            <div class="metadata-item"><i class="fas fa-university"></i><span>University of Ghana Medical School</span></div>
        </div>
    </div>
    {dash}
    <div class="tab-navigation">{nav}</div>
    {tabs_html}
    <div class="footer">
        <h3>ENTEROSCOPE Gene-Centric ECC Reporter</h3>
        <p>University of Ghana Medical School | Brown Beckley &lt;brownbeckley94@gmail.com&gt;</p>
        <p>Generated on {d['metadata']['analysis_date']}</p>
    </div>
</div>
</body>
</html>'''

        output_dir.mkdir(parents=True, exist_ok=True)
        out_path = output_dir / 'enteroscope_gene_centric_report.html'
        out_path.write_text(html_content, encoding='utf-8')
        return out_path


# ============================================================
# MAIN
# ============================================================
def main():
    parser = argparse.ArgumentParser(
        description='ENTEROSCOPE - Gene-Centric ECC Reporter (HTML-only parsing)')
    parser.add_argument('-i', '--input-dir', required=True,
                        help='Directory containing ENTEROSCOPE HTML summaries')
    parser.add_argument('-o', '--output-dir', required=True,
                        help='Output directory for the final report')
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    if not input_dir.is_dir():
        print(f'ERROR: input directory not found: {input_dir}', file=sys.stderr)
        sys.exit(1)

    print(f'🔍 Scanning {input_dir} for ENTEROSCOPE HTML summaries...')
    p = EnteroscopeHTMLParser()
    files = p.discover(input_dir)
    if not files:
        print('ERROR: no recognised ENTEROSCOPE HTML files found.', file=sys.stderr)
        sys.exit(1)
    print(f'   Found {len(files)} file(s):')
    for t, path in sorted(files.items()):
        print(f'     [{t}] {path.name}')

    # Parse each
    parsed = {}
    if 'mlst' in files:
        parsed['mlst'] = p.parse_mlst_summary(files['mlst'])
        print(f"   ✓ MLST: {len(parsed['mlst']['per_sample'])} samples")
    if 'qc' in files:
        parsed['qc'] = p.parse_fastqc_summary(files['qc'])
        print(f"   ✓ QC: {len(parsed['qc']['per_sample'])} samples")
    if 'hsp60' in files:
        parsed['hsp60'] = p.parse_hsp60_summary(files['hsp60'])
        print(f"   ✓ hsp60: {len(parsed['hsp60']['per_sample'])} samples")
    if 'mge' in files:
        parsed['mge'] = p.parse_mge_summary(files['mge'])
        print(f"   ✓ MGE: {len(parsed['mge']['per_sample'])} samples")
    if 'amrfinder' in files:
        parsed['amrfinder'] = p.parse_abricate_summary(files['amrfinder'], 'amrfinder')
        print(f"   ✓ AMRfinder: {len(parsed['amrfinder']['genes_by_genome'])} genomes, "
              f"{len(parsed['amrfinder']['gene_frequencies'])} genes")

    parsed['abricate'] = {}
    for key, path in files.items():
        if key.startswith('abricate_'):
            db = key.replace('abricate_', '')
            parsed['abricate'][db] = p.parse_abricate_summary(path, db)
            print(f"   ✓ {db.upper()}: {len(parsed['abricate'][db]['genes_by_genome'])} genomes, "
                  f"{len(parsed['abricate'][db]['gene_frequencies'])} genes")

    # Integrate
    print('🔗 Integrating...')
    analyzer = EnteroscopeAnalyzer()
    integrated = analyzer.integrate(parsed)
    print(f"   Total samples: {len(integrated['samples'])}")

    # Generate
    print('🎨 Generating HTML report...')
    gen = EnteroscopeHTMLGenerator()
    out_path = gen.generate(integrated, Path(args.output_dir))
    print(f'✅ Report written: {out_path}')


if __name__ == '__main__':
    main()
