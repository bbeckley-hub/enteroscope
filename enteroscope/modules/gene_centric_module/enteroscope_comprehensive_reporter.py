#!/usr/bin/env python3
"""
Enteroscope Comprehensive Report Generator
===========================================
Unified report from MLST, hsp60, and FASTA-QC results — species-level overview
for the Enterobacter cloacae complex (ECC).

Reads (all OPTIONAL — missing files simply produce 'Not Assigned'):
    mlst_summary.tsv      (from mlst_module)
    hsp60_summary.tsv     (from hsp60_module)
    FASTA_QC_summary.tsv  (from qc_module)

Writes:
    enteroscope_comprehensive_report.{tsv,json,html}

Author:  Brown Beckley <brownbeckley94@gmail.com>
Date:    2026-12-28
Affiliation: University of Ghana Medical School — Department of Medical Biochemistry
"""

import os
import re
import sys
import json
import random
import argparse
import pandas as pd
from pathlib import Path
from collections import Counter
from datetime import datetime

# ---------------------------------------------------------------------------
# Science quotes (rotated in HTML)
# ---------------------------------------------------------------------------
SCIENCE_QUOTES = [
    {"text": "The important thing is not to stop questioning. Curiosity has its own reason for existing.", "author": "Albert Einstein"},
    {"text": "Science is not only a disciple of reason but also one of romance and passion.", "author": "Stephen Hawking"},
    {"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"},
    {"text": "The good thing about science is that it's true whether or not you believe in it.", "author": "Neil deGrasse Tyson"},
    {"text": "In science, there are no shortcuts to truth.", "author": "Karl Popper"},
    {"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"},
    {"text": "The science of today is the technology of tomorrow.", "author": "Edward Teller"},
    {"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"},
    {"text": "Research is what I'm doing when I don't know what I'm doing.", "author": "Wernher von Braun"},
    {"text": "The universe is not required to be in perfect harmony with human ambition.", "author": "Carl Sagan"},
    {"text": "In the ECC, hsp60 is the skeleton key — it opens the door that 16S leaves shut.", "author": "Brown Beckley"},
    {"text": "MLST gives you the lineage; hsp60 gives you the species; together they tell the story.", "author": "Brown Beckley"},
    {"text": "Thank you for using ENTEROSCOPE — please share any feature suggestions you have in mind.", "author": "Brown Beckley"},
    {"text": "Enteroscope turns the notoriously fuzzy Enterobacter cloacae complex into crisp, actionable taxa.", "author": "Brown Beckley"},
]

# ---------------------------------------------------------------------------
# Null-value set
# ---------------------------------------------------------------------------
NULL_VALUES = {
    '-', 'ND', '', 'UNKNOWN', 'NA', 'None', 'nan', 'NaN',
    'Not Assigned', 'Not available', 'not available', 'not assigned',
    '—', 'N/A',
}

# ---------------------------------------------------------------------------
# Recognised input files (all optional)
# ---------------------------------------------------------------------------
INPUT_FILES = {
    'mlst':  'mlst_summary.tsv',
    'hsp60': 'hsp60_summary.tsv',
    'qc':    'FASTA_QC_summary.tsv',
}

# ---------------------------------------------------------------------------
# Colour palette
# ---------------------------------------------------------------------------
STATUS_COLORS = {
    'Pass':   ('#15803d', '#166534'),
    'Review': ('#b45309', '#92400e'),
    'Failed': ('#b91c1c', '#7f1d1d'),
}

CLUSTER_COLORS = {
    'Cluster_I':    ('#10b981', '#047857'),   # E. asburiae
    'Cluster_II':   ('#3b82f6', '#1e40af'),   # E. kobei
    'Cluster_III':  ('#8b5cf6', '#5b21b6'),
    'Cluster_IV':   ('#a855f7', '#6b21a8'),   # E. roggenkampii
    'Cluster_V':    ('#ec4899', '#be185d'),   # E. ludwigii
    'Cluster_VI':   ('#f59e0b', '#b45309'),
    'Cluster_VII':  ('#f97316', '#c2410c'),   # E. hormaechei
    'Cluster_VIII': ('#14b8a6', '#0f766e'),
    'Cluster_IX':   ('#06b6d4', '#0e7490'),   # E. bugandensis
    'Cluster_X':    ('#ef4444', '#b91c1c'),
    'Cluster_XI':   ('#dc2626', '#991b1b'),   # E. cloacae
    'Cluster_xii':  ('#6366f1', '#3730a3'),
    'Cluster_xiii': ('#4f46e5', '#3730a3'),   # E. wuhouensis
}
DEFAULT_COLOR = ('#64748b', '#334155')

SPECIES_COLORS = {
    'Enterobacter asburiae':    ('#10b981', '#047857'),
    'Enterobacter kobei':       ('#3b82f6', '#1e40af'),
    'Enterobacter roggenkampii':('#a855f7', '#6b21a8'),
    'Enterobacter ludwigii':    ('#ec4899', '#be185d'),
    'Enterobacter hormaechei':  ('#f97316', '#c2410c'),
    'Enterobacter bugandensis': ('#06b6d4', '#0e7490'),
    'Enterobacter cloacae':     ('#dc2626', '#991b1b'),
    'Enterobacter wuhouensis':  ('#4f46e5', '#3730a3'),
}

CONCORDANCE_INFO = {
    'Confirmed ECC':          ('#15803d', '✓', 'ecc',     'ECC confirmed by ANI and hsp60'),
    'Consistent ECC':         ('#15803d', '✓', 'ecc',     'Consistent MLST + hsp60'),
    'hsp60 ECC (MLST failed)':('#0f766e', 'ℹ', 'ecc',     'hsp60 Pass but MLST failed'),
    'Needs review':           ('#b45309', '⚠', 'review',  'Needs manual review'),
    'Likely non-ECC':         ('#ea580c', '⚠', 'non-ecc', 'hsp60 Review + MLST Failed'),
    'Non-ECC':                ('#b91c1c', '✗', 'non-ecc', 'QC ANI does not confirm ECC'),
    'hsp60 Failed':           ('#64748b', '?', 'review',  'hsp60 did not assign'),
    'Failed (both)':          ('#b91c1c', '✗', 'review',  'MLST and hsp60 both failed'),
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def esc(v):
    """Escape a value for safe HTML embedding."""
    if v is None:
        return ""
    return (str(v).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;").replace("'", "&#39;"))


def normalize_sample_name(sample_name):
    """Strip FASTA/compression extensions for cross-file matching."""
    if not sample_name:
        return ""
    s = str(sample_name).strip()
    for ext in ('.fna.gz', '.fasta.gz', '.fa.gz', '.fn.gz',
                '.fna', '.fasta', '.fa', '.fn', '.gb', '.gbk', '.gbff'):
        if s.endswith(ext):
            return s[:-len(ext)]
    return s


def _clean(value, default="Not Assigned"):
    """Return a cleaned string value, defaulting on empty / unknown."""
    if value is None:
        return default
    v = str(value).strip()
    if not v or v in NULL_VALUES or v.lower() in {x.lower() for x in NULL_VALUES}:
        return default
    return v


def _num(v, default=None):
    """Parse a numeric value; return default on failure."""
    if v is None:
        return default
    s = str(v).replace(',', '').strip().rstrip('%')
    if not s or s.lower() in ('nan', 'na', 'nd', 'not assigned'):
        return default
    try:
        return float(s)
    except (ValueError, TypeError):
        return default


def _safe_read_tsv(path):
    """Read a TSV; return an empty DataFrame on error. Logs skipped rows."""
    try:
        return pd.read_csv(
            path, sep='\t', dtype=str,
            on_bad_lines='warn', keep_default_na=False,
            engine='python',
        )
    except Exception as e:
        print(f"   ✗ Error reading {path}: {e}")
        return pd.DataFrame()


def _exact_col(df, candidates):
    for cand in candidates:
        lc = cand.lower().strip()
        for col in df.columns:
            if col.lower().strip() == lc:
                return col
    return None


def _partial_col(df, *keywords):
    for col in df.columns:
        cl = col.lower()
        if all(k.lower() in cl for k in keywords):
            return col
    return None


def _clean_taxon(raw):
    """Clean a taxon string; split trailing decimal ('Species92.48') and ' NA'."""
    if raw is None:
        return '', ''
    s = str(raw).strip()
    if not s or s in NULL_VALUES:
        return '', ''

    # Trailing decimal (identity merged with species name)
    m = re.match(r'^(.*?)(\d+\.\d+)$', s)
    if m:
        return m.group(1).strip(), m.group(2)

    # Trailing ' NA'
    if s.endswith(' NA'):
        s = s[:-3].strip()

    return s, ''


# ===========================================================================
# LOADERS
# ===========================================================================
def load_mlst_data(mlst_file):
    """Load MLST summary TSV."""
    print(f"📊 Loading MLST data from: {mlst_file}")
    if not Path(mlst_file).exists():
        print("   ⚠️  File not found — MLST columns will be 'Not Assigned'")
        return {}
    df = _safe_read_tsv(mlst_file)
    if df.empty:
        return {}

    sample_col = _exact_col(df, ['Sample', 'sample', 'Sample_ID', 'sample_id'])
    if not sample_col:
        print("   ✗ No Sample column found")
        return {}

    st_col       = _exact_col(df, ['ST', 'st', 'MLST', 'Sequence Type', 'Sequence_Type'])
    status_col   = _exact_col(df, ['Status', 'status'])
    profile_col  = _exact_col(df, ['Allele_Profile', 'allele_profile', 'Profile', 'profile'])

    out = {}
    for _, row in df.iterrows():
        sample = normalize_sample_name(row.get(sample_col, ''))
        if not sample:
            continue
        raw_st = _clean(row.get(st_col), "ND") if st_col else "ND"
        if raw_st in ('ND', 'Not Assigned', 'Failed', '') or raw_st.upper().startswith('ST'):
            st_display = raw_st
        else:
            st_display = f"ST{raw_st}"
        out[sample] = {
            'mlst_st':     st_display,
            'mlst_status': _clean(row.get(status_col), "Failed") if status_col else "Failed",
            'mlst_profile': _clean(row.get(profile_col), "") if profile_col else "",
        }
    print(f"   ✓ Loaded {len(out)} samples")
    return out


def load_hsp60_data(hsp60_file):
    """Load hsp60 summary TSV."""
    print(f"📊 Loading hsp60 data from: {hsp60_file}")
    if not Path(hsp60_file).exists():
        print("   ⚠️  File not found — hsp60 columns will be 'Not Assigned'")
        return {}
    df = _safe_read_tsv(hsp60_file)
    if df.empty:
        return {}

    sample_col  = _exact_col(df, ['Sample', 'sample', 'Sample_ID', 'sample_id'])
    if not sample_col:
        print("   ✗ No Sample column found")
        return {}

    cluster_col = (_exact_col(df, ['Hsp60 Cluster', 'hsp60_cluster', 'Cluster'])
                   or _partial_col(df, 'hsp60', 'cluster')
                   or _partial_col(df, 'cluster'))
    sutton_col  = _partial_col(df, 'sutton') or _partial_col(df, 'clade')
    wu_col      = (_partial_col(df, 'wu', 'taxon')
                   or _partial_col(df, 'wu', 'species')
                   or _partial_col(df, 'wu'))
    status_col  = _exact_col(df, ['Status', 'status'])
    ident_col   = _partial_col(df, 'identity')
    asm_col     = _partial_col(df, 'assembly')
    contigs_col = _partial_col(df, 'contigs', 'tested') or _partial_col(df, 'contigs')

    out = {}
    for _, row in df.iterrows():
        sample = normalize_sample_name(row.get(sample_col, ''))
        if not sample:
            continue

        species, recovered_id = _clean_taxon(row.get(wu_col, '')) if wu_col else ('', '')
        sutton_raw = _clean(row.get(sutton_col, ''), '') if sutton_col else ''
        sutton, _ = _clean_taxon(sutton_raw) if sutton_raw else ('', '')

        ident_raw = _clean(row.get(ident_col, ''), '') if ident_col else ''
        ident = _num(ident_raw)
        if ident is None and recovered_id:
            ident = _num(recovered_id)

        out[sample] = {
            'hsp60_status':   _clean(row.get(status_col), "Failed") if status_col else "Failed",
            'hsp60_cluster':  _clean(row.get(cluster_col), "Not Assigned") if cluster_col else "Not Assigned",
            'species_wu':     species or "Not Assigned",
            'sutton_clade':   sutton or "Not Assigned",
            'hsp60_identity': ident,
            'hsp60_assembly': _clean(row.get(asm_col), "Not Assigned") if asm_col else "Not Assigned",
            'hsp60_contigs':  _clean(row.get(contigs_col), "") if contigs_col else "",
        }
    print(f"   ✓ Loaded {len(out)} samples")
    return out


def load_qc_data(qc_file):
    """Load FASTA QC summary TSV — only the metrics we surface in the report."""
    print(f"📊 Loading QC data from: {qc_file}")
    if not Path(qc_file).exists():
        print("   ⚠️  File not found — QC columns will be 'Not Assigned'")
        return {}
    df = _safe_read_tsv(qc_file)
    if df.empty:
        return {}

    sample_col = _exact_col(df, ['Filename', 'Sample', 'sample', 'File'])
    if not sample_col:
        print("   ✗ No Sample/Filename column found")
        return {}

    n50_col      = _exact_col(df, ['N50'])
    gc_col       = _exact_col(df, ['GC Content (%)']) or _partial_col(df, 'gc', 'content')
    bases_col    = _exact_col(df, ['Total Bases']) or _exact_col(df, ['Total Length'])
    seqs_col     = _exact_col(df, ['Total Sequences'])
    size_col     = _exact_col(df, ['File Size (MB)']) or _partial_col(df, 'file', 'size')
    species_col  = _exact_col(df, ['Best Species'])
    ani_col      = _exact_col(df, ['ANI (%)']) or _partial_col(df, 'ani')
    ecc_conf_col = _exact_col(df, ['ECC Confirmed'])
    contam_col   = _exact_col(df, ['Contamination Suspected'])
    warn_col     = _exact_col(df, ['Warnings'])
    ecc_stat_col = _exact_col(df, ['ECC Status'])

    out = {}
    for _, row in df.iterrows():
        sample = normalize_sample_name(row.get(sample_col, ''))
        if not sample:
            continue

        # The 'ECC Status' column in the QC output actually contains text warnings
        # like "GC:Normal,Size:Normal" — keep it as a warning string.
        ecc_status_raw = _clean(row.get(ecc_stat_col, ''), '') if ecc_stat_col else ''
        warnings_text = ''
        if ecc_status_raw and (':' in ecc_status_raw or 'GC' in ecc_status_raw
                               or 'Size' in ecc_status_raw):
            warnings_text = ecc_status_raw

        warn_count = _num(row.get(warn_col)) if warn_col else None

        out[sample] = {
            'qc_n50':           _num(row.get(n50_col)) if n50_col else None,
            'qc_gc':            _num(row.get(gc_col)) if gc_col else None,
            'qc_bases':         _num(row.get(bases_col)) if bases_col else None,
            'qc_sequences':     _num(row.get(seqs_col)) if seqs_col else None,
            'qc_file_size_mb':  _num(row.get(size_col)) if size_col else None,
            'qc_best_species':  _clean(row.get(species_col), "Not Assigned") if species_col else "Not Assigned",
            'qc_ani':           _num(row.get(ani_col)) if ani_col else None,
            'qc_ecc_confirmed': _clean(row.get(ecc_conf_col), "") if ecc_conf_col else "",
            'qc_contamination': _clean(row.get(contam_col), "") if contam_col else "",
            'qc_warnings_text': warnings_text,
            'qc_warn_count':    warn_count,
        }
    print(f"   ✓ Loaded {len(out)} samples")
    return out


# ===========================================================================
# COMBINE
# ===========================================================================
def _compute_concordance(row):
    """Assign a concordance verdict based on the available signals."""
    hsp = row.get('hsp60_status', 'Not Assigned')
    mlst = row.get('mlst_status', 'Not Assigned')
    ecc_conf = str(row.get('qc_ecc_confirmed', '')).strip().lower()

    if ecc_conf == 'no':
        return 'Non-ECC'
    if hsp == 'Review' and mlst != 'Pass':
        return 'Likely non-ECC'
    if hsp == 'Pass' and mlst == 'Pass':
        if ecc_conf == 'yes':
            return 'Confirmed ECC'
        return 'Consistent ECC'
    if hsp == 'Pass' and mlst != 'Pass':
        return 'hsp60 ECC (MLST failed)'
    if hsp == 'Failed' and mlst != 'Pass':
        return 'Failed (both)'
    if hsp == 'Failed':
        return 'hsp60 Failed'
    return 'Needs review'


def combine_data(mlst_data, hsp60_data, qc_data):
    """Merge all sources keyed by normalised sample name."""
    print("\n🔗 Combining data from all sources...")
    all_samples = set()
    for d in (mlst_data, hsp60_data, qc_data):
        all_samples.update(d.keys())

    if not all_samples:
        print("   ⚠️  No samples found in any source")
        return []

    combined = []
    for sample in sorted(all_samples):
        m = mlst_data.get(sample, {}) or {}
        h = hsp60_data.get(sample, {}) or {}
        q = qc_data.get(sample, {}) or {}

        # Species: Wu taxon primary, QC Best Species fallback
        species_wu = h.get('species_wu', 'Not Assigned')
        qc_species = q.get('qc_best_species', 'Not Assigned')
        species = species_wu if species_wu not in ('Not Assigned', '', None) else qc_species

        row = {
            'sample':           sample,
            'species':          species,
            'species_wu':       species_wu,
            'qc_species':       qc_species,
            'cluster':          h.get('hsp60_cluster', 'Not Assigned'),
            'sutton_clade':     h.get('sutton_clade', 'Not Assigned'),
            'mlst_st':          m.get('mlst_st', 'Not Assigned'),
            'mlst_status':      m.get('mlst_status', 'Not Assigned'),
            'hsp60_status':     h.get('hsp60_status', 'Not Assigned'),
            'hsp60_identity':   h.get('hsp60_identity'),
            'qc_ani':           q.get('qc_ani'),
            'qc_n50':           q.get('qc_n50'),
            'qc_gc':            q.get('qc_gc'),
            'qc_bases':         q.get('qc_bases'),
            'qc_sequences':     q.get('qc_sequences'),
            'qc_ecc_confirmed': q.get('qc_ecc_confirmed', ''),
            'qc_contamination': q.get('qc_contamination', ''),
            'qc_warnings_text': q.get('qc_warnings_text', ''),
        }
        row['concordance'] = _compute_concordance(row)
        combined.append(row)

    print(f"   ✓ Combined data for {len(combined)} samples")
    return combined


def compute_distributions(data):
    """Compute distribution counts for the categorical fields."""
    def _build(key, label, ordered_by_count=True):
        c = Counter()
        missing = 0
        for row in data:
            v = row.get(key, "Not Assigned")
            if v in (None, '', 'Not Assigned', 'Unknown', 'ND'):
                missing += 1
            else:
                c[v] += 1
        items = sorted(c.items(), key=lambda kv: (-kv[1] if ordered_by_count else kv[0], kv[0]))
        return {
            'label': label,
            'unique_count': len(items),
            'counts': [{'value': v, 'count': n} for v, n in items],
            'not_assigned': missing,
        }

    return {
        'species':     _build('species',     'Species'),
        'cluster':     _build('cluster',     'hsp60 Cluster'),
        'sutton_clade':_build('sutton_clade','Sutton Clade'),
        'mlst_st':     _build('mlst_st',     'MLST ST'),
        'concordance': _build('concordance', 'Concordance'),
    }


# ===========================================================================
# TSV REPORT
# ===========================================================================
TSV_COLUMNS = [
    ('sample',           'Sample'),
    ('species',          'Species'),
    ('qc_species',       'QC Species'),
    ('cluster',          'Hsp60 Cluster'),
    ('sutton_clade',     'Sutton Clade'),
    ('mlst_st',          'MLST ST'),
    ('mlst_status',      'MLST Status'),
    ('hsp60_status',     'Hsp60 Status'),
    ('hsp60_identity',   'Hsp60 % Identity'),
    ('qc_ani',           'ANI (%)'),
    ('qc_n50',           'N50 (bp)'),
    ('qc_gc',            'GC (%)'),
    ('qc_bases',         'Size (bp)'),
    ('qc_sequences',     'Contigs'),
    ('qc_ecc_confirmed', 'ECC Confirmed'),
    ('qc_contamination', 'Contamination'),
    ('concordance',      'Concordance'),
    ('qc_warnings_text', 'QC Warnings'),
]


def generate_tsv_report(data, output_file):
    print(f"\n📄 Generating TSV report: {output_file}")
    try:
        df = pd.DataFrame(data)
        for col_key, _ in TSV_COLUMNS:
            if col_key not in df.columns:
                df[col_key] = ""
        df = df[[k for k, _ in TSV_COLUMNS]]
        df.columns = [label for _, label in TSV_COLUMNS]
        df.to_csv(output_file, sep='\t', index=False, na_rep='ND')
        print("   ✓ TSV report generated successfully")
        return True
    except Exception as e:
        print(f"   ✗ Error generating TSV: {e}")
        return False


# ===========================================================================
# JSON REPORT
# ===========================================================================
def generate_json_report(data, distributions, missing_sources, output_file):
    print(f"📄 Generating JSON report: {output_file}")
    try:
        total = len(data)
        hsp_pass = sum(1 for d in data if d['hsp60_status'] == 'Pass')
        hsp_review = sum(1 for d in data if d['hsp60_status'] == 'Review')
        hsp_failed = sum(1 for d in data if d['hsp60_status'] == 'Failed')
        mlst_pass = sum(1 for d in data if d['mlst_status'] == 'Pass')
        ecc_confirmed = sum(1 for d in data if str(d['qc_ecc_confirmed']).lower() == 'yes')
        non_ecc = sum(1 for d in data if d['concordance'] == 'Non-ECC')

        report = {
            'metadata': {
                'generated_date': datetime.now().isoformat(),
                'total_samples': total,
                'report_type': 'Enteroscope Comprehensive Report',
                'version': '1.0',
                'author': 'Brown Beckley',
                'email': 'brownbeckley94@gmail.com',
                'affiliation': 'University of Ghana Medical School - Department of Medical Biochemistry',
                'missing_sources': [{'label': k, 'file': f} for k, f in missing_sources],
            },
            'statistics': {
                'total_samples': total,
                'hsp60_passed': hsp_pass,
                'hsp60_review': hsp_review,
                'hsp60_failed': hsp_failed,
                'hsp60_pass_rate': round((hsp_pass / total * 100) if total else 0, 1),
                'mlst_passed': mlst_pass,
                'mlst_pass_rate': round((mlst_pass / total * 100) if total else 0, 1),
                'ecc_confirmed': ecc_confirmed,
                'non_ecc': non_ecc,
                'unique_species': distributions['species']['unique_count'],
                'unique_clusters': distributions['cluster']['unique_count'],
                'unique_sts': distributions['mlst_st']['unique_count'],
            },
            'distributions': distributions,
            'samples': data,
        }

        with open(output_file, 'w', encoding='utf-8') as f:
            json.dump(report, f, indent=2, ensure_ascii=False, default=str)
        print("   ✓ JSON report generated successfully")
        return True
    except Exception as e:
        print(f"   ✗ Error generating JSON: {e}")
        return False


# ===========================================================================
# HTML HELPERS
# ===========================================================================
def _cluster_color(cluster):
    return CLUSTER_COLORS.get(cluster, DEFAULT_COLOR)


def _species_color(species):
    return SPECIES_COLORS.get(species, DEFAULT_COLOR)


def _status_pill(status):
    """Render a small Pass/Review/Failed pill."""
    top, bottom = STATUS_COLORS.get(status, ('#64748b', '#334155'))
    return (f'<span class="status-pill" '
            f'style="background: linear-gradient(135deg, {top} 0%, {bottom} 100%);">'
            f'{esc(status)}</span>')


def _species_pill(species):
    """Coloured pill for a species name."""
    if not species or species in ('Not Assigned', ''):
        return '<span class="muted">—</span>'
    top, bottom = _species_color(species)
    return (f'<span class="species-pill" '
            f'style="background: linear-gradient(135deg, {top} 0%, {bottom} 100%);">'
            f'{esc(species)}</span>')


def _cluster_pill(cluster):
    if not cluster or cluster in ('Not Assigned', ''):
        return '<span class="muted">—</span>'
    top, bottom = _cluster_color(cluster)
    return (f'<span class="cluster-pill" '
            f'style="background: linear-gradient(135deg, {top} 0%, {bottom} 100%);">'
            f'{esc(cluster)}</span>')


def _concordance_pill(concordance):
    info = CONCORDANCE_INFO.get(concordance)
    if not info:
        return f'<span class="muted">{esc(concordance)}</span>'
    color, icon, _, _ = info
    return (f'<span class="conc-pill" style="color: {color}; '
            f'border-color: {color};">{icon} {esc(concordance)}</span>')


def _fmt_n50(bp):
    if bp is None:
        return '<span class="muted">—</span>'
    try:
        bp = float(bp)
    except (ValueError, TypeError):
        return '<span class="muted">—</span>'
    if bp >= 1e6:
        return f"{bp/1e6:.2f} Mb"
    if bp >= 1e3:
        return f"{bp/1e3:.1f} Kb"
    return f"{bp:.0f} bp"


def _fmt_size_bp(bp):
    if bp is None:
        return '<span class="muted">—</span>'
    try:
        bp = float(bp)
    except (ValueError, TypeError):
        return '<span class="muted">—</span>'
    return f"{bp/1e6:.2f} Mb"


def _fmt_pct(v):
    if v is None:
        return '<span class="muted">—</span>'
    try:
        return f"{float(v):.2f}%"
    except (ValueError, TypeError):
        return '<span class="muted">—</span>'


def _fmt_num(v, decimals=1):
    if v is None:
        return '<span class="muted">—</span>'
    try:
        return f"{float(v):.{decimals}f}"
    except (ValueError, TypeError):
        return '<span class="muted">—</span>'


def _build_distribution_card(title, icon, distribution, color_lookup):
    """Distribution card with gradient header and coloured bars."""
    unique = distribution['unique_count']
    counts = distribution['counts']
    not_assigned = distribution['not_assigned']

    if not counts:
        bars = '<div class="dist-empty">No values available</div>'
    else:
        total = sum(c['count'] for c in counts)
        max_count = max(c['count'] for c in counts)
        bars = ''
        for c in counts[:15]:
            top, bottom = color_lookup(c['value']) if color_lookup else ('#64748b', '#334155')
            pct = (c['count'] / total * 100) if total else 0
            width = (c['count'] / max_count * 100) if max_count else 0
            bars += f'''
            <div class="dist-row">
                <div class="dist-label" title="{esc(c['value'])}">{esc(c['value'])}</div>
                <div class="dist-bar-track">
                    <div class="dist-bar-fill"
                         style="width: {width:.1f}%;
                                background: linear-gradient(90deg, {top} 0%, {bottom} 100%);">
                        <span class="dist-bar-count">{c['count']} ({pct:.1f}%)</span>
                    </div>
                </div>
            </div>'''

    footnote = ''
    if not_assigned:
        footnote = (f'<div class="dist-footnote">⚠️ Not assigned / unknown: '
                    f'<strong>{not_assigned}</strong></div>')

    return f'''
    <div class="dist-card">
        <div class="dist-header">
            <div class="dist-title">{icon} {esc(title)}</div>
            <div class="dist-unique">
                <span class="dist-unique-num">{unique}</span>
                <span class="dist-unique-lbl">unique</span>
            </div>
        </div>
        <div class="dist-body">{bars}{footnote}</div>
    </div>'''


# ===========================================================================
# HTML REPORT
# ===========================================================================
def generate_html_report(data, distributions, missing_sources, output_file):
    print(f"📄 Generating HTML report: {output_file}")
    try:
        random_quote = random.choice(SCIENCE_QUOTES)

        total = len(data)
        hsp_pass = sum(1 for d in data if d['hsp60_status'] == 'Pass')
        hsp_review = sum(1 for d in data if d['hsp60_status'] == 'Review')
        hsp_failed = sum(1 for d in data if d['hsp60_status'] == 'Failed')
        mlst_pass = sum(1 for d in data if d['mlst_status'] == 'Pass')
        ecc_confirmed = sum(1 for d in data if str(d['qc_ecc_confirmed']).lower() == 'yes')
        non_ecc = sum(1 for d in data if d['concordance'] in ('Non-ECC', 'Likely non-ECC'))

        # Count concordance groups for filter pills
        ecc_group = sum(1 for d in data if d['concordance'] in
                        ('Confirmed ECC', 'Consistent ECC', 'hsp60 ECC (MLST failed)'))
        non_ecc_group = sum(1 for d in data if d['concordance'] in
                            ('Non-ECC', 'Likely non-ECC'))
        review_group = total - ecc_group - non_ecc_group

        # Build table rows
        table_rows = ''
        for row in data:
            conc = row['concordance']
            group = 'ecc' if conc in ('Confirmed ECC', 'Consistent ECC',
                                      'hsp60 ECC (MLST failed)') else \
                    'non-ecc' if conc in ('Non-ECC', 'Likely non-ECC') else 'review'
            warnings_html = ''
            if row.get('qc_warnings_text'):
                warnings_html = f'<span class="warn-text">⚠ {esc(row["qc_warnings_text"])}</span>'

            table_rows += f'''
            <tr data-concordance-group="{group}">
                <td class="col-sample"><strong>{esc(row['sample'])}</strong></td>
                <td>{_species_pill(row['species'])}</td>
                <td>{_cluster_pill(row['cluster'])}</td>
                <td class="col-small">{esc(row['sutton_clade'])}</td>
                <td class="col-mlst">{esc(row['mlst_st'])}</td>
                <td>{_status_pill(row['mlst_status'])}</td>
                <td>{_status_pill(row['hsp60_status'])}</td>
                <td class="col-num">{_fmt_pct(row['hsp60_identity'])}</td>
                <td class="col-num">{_fmt_n50(row['qc_n50'])}</td>
                <td class="col-num">{_fmt_pct(row['qc_gc'])}</td>
                <td class="col-num">{_fmt_size_bp(row['qc_bases'])}</td>
                <td class="col-ecc">{esc(row['qc_ecc_confirmed']) or '—'}</td>
                <td class="col-num">{_fmt_pct(row['qc_ani'])}</td>
                <td>{_concordance_pill(conc)}</td>
                <td class="col-warn">{warnings_html}</td>
            </tr>'''

        # Missing-sources banner
        missing_banner = ''
        if missing_sources:
            items = ''.join(
                f'<li><code>{esc(fname)}</code> — <em>{esc(label)}</em></li>'
                for label, fname in missing_sources
            )
            missing_banner = f'''
        <div class="missing-banner">
            <div class="missing-banner-title">⚠️ Some input files were not found — those columns are shown as <code>Not Assigned</code></div>
            <ul class="missing-banner-list">{items}</ul>
            <div class="missing-banner-hint">Run the corresponding module and re-run this report.</div>
        </div>'''

        # Concordance alert banner
        concordance_banner = ''
        if non_ecc > 0:
            concordance_banner = f'''
        <div class="concordance-banner">
            <div class="concordance-banner-icon">🔬</div>
            <div>
                <strong>Species diversity detected:</strong>
                {total - non_ecc} Enterobacter cloacae complex isolate(s) and
                <strong>{non_ecc} non-ECC / likely non-ECC isolate(s)</strong>.
                Check the <em>Concordance</em> column and the <em>QC Species</em> column
                for details.
            </div>
        </div>'''

        # Build distribution cards
        dist_species = _build_distribution_card(
            'Species Distribution', '🧬', distributions['species'], _species_color)
        dist_cluster = _build_distribution_card(
            'hsp60 Cluster Distribution', '🧪', distributions['cluster'], _cluster_color)
        dist_clade = _build_distribution_card(
            'Sutton Clade Distribution', '🌿', distributions['sutton_clade'], None)
        dist_concordance = _build_distribution_card(
            'Concordance Distribution', '🔗', distributions['concordance'], None)

        html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>ENTEROSCOPE — Comprehensive Report</title>
<style>
* {{ margin: 0; padding: 0; box-sizing: border-box; }}
body {{
    font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
    background: #f8fafc;
    color: #0f172a;
    line-height: 1.6;
    padding: 20px;
    min-height: 100vh;
}}
.container {{ max-width: 1600px; margin: 0 auto; }}

/* ---------- Header ---------- */
.header {{
    background: linear-gradient(135deg, #0f172a 0%, #1e293b 60%, #0f766e 100%);
    color: #ffffff;
    padding: 30px;
    border-radius: 14px;
    margin-bottom: 24px;
    box-shadow: 0 10px 30px rgba(15, 23, 42, 0.25);
    text-align: center;
}}
.header-ascii {{
    font-family: 'Courier New', monospace;
    font-size: 13px;
    line-height: 1.1;
    white-space: pre;
    color: #5eead4;
    text-shadow: 0 0 12px rgba(94, 234, 212, 0.55);
    margin-bottom: 12px;
    overflow-x: auto;
}}
.header h1 {{ font-size: 1.6em; letter-spacing: 4px; color: #ffffff; margin-bottom: 6px; }}
.header .subtitle {{ color: #cbd5e1; font-size: 0.92em; }}
.quote-container {{
    background: rgba(255, 255, 255, 0.08);
    border: 1px solid rgba(94, 234, 212, 0.25);
    border-radius: 10px;
    padding: 16px 20px;
    margin-top: 18px;
    min-height: 70px;
    display: flex;
    flex-direction: column;
    justify-content: center;
    transition: opacity 0.5s ease-in-out;
}}
.quote-text {{ font-size: 0.95em; font-style: italic; color: #e2e8f0; margin-bottom: 6px; }}
.quote-author {{ font-size: 0.8em; color: #5eead4; font-weight: bold; }}

/* ---------- Missing banner ---------- */
.missing-banner {{
    background: #fef3c7;
    border-left: 5px solid #f59e0b;
    border-radius: 8px;
    padding: 14px 18px;
    margin-bottom: 20px;
    color: #78350f;
    font-size: 13px;
}}
.missing-banner-title {{ font-weight: 700; margin-bottom: 6px; }}
.missing-banner-list {{ margin: 6px 0 6px 22px; }}
.missing-banner-list code {{
    background: rgba(120, 53, 15, 0.15);
    padding: 1px 6px;
    border-radius: 4px;
    font-size: 12px;
}}
.missing-banner-hint {{ font-size: 12px; opacity: 0.8; margin-top: 4px; }}

/* ---------- Concordance banner ---------- */
.concordance-banner {{
    background: linear-gradient(135deg, #ecfeff 0%, #f0fdfa 100%);
    border-left: 5px solid #0f766e;
    border-radius: 8px;
    padding: 16px 20px;
    margin-bottom: 20px;
    display: flex;
    gap: 16px;
    align-items: center;
    color: #134e4a;
    font-size: 0.95em;
}}
.concordance-banner-icon {{ font-size: 1.8em; }}

/* ---------- Stats dashboard ---------- */
.stats-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
    gap: 14px;
    margin-bottom: 24px;
}}
.stat-card {{
    background: #ffffff;
    padding: 18px 14px;
    border-radius: 10px;
    text-align: center;
    box-shadow: 0 2px 12px rgba(15, 23, 42, 0.06);
    border-top: 3px solid #0f766e;
    transition: transform 0.2s ease, box-shadow 0.2s ease;
}}
.stat-card:hover {{ transform: translateY(-4px); box-shadow: 0 8px 20px rgba(15, 23, 42, 0.12); }}
.stat-value {{ font-size: 1.8em; font-weight: 800; color: #0f766e; margin-bottom: 2px; }}
.stat-label {{
    font-size: 0.75em; color: #64748b; text-transform: uppercase;
    letter-spacing: 0.5px; font-weight: 600;
}}
.stat-sub {{ font-size: 0.75em; color: #94a3b8; margin-top: 2px; }}
.stat-card.pass {{ border-top-color: #15803d; }}
.stat-card.pass .stat-value {{ color: #15803d; }}
.stat-card.review {{ border-top-color: #b45309; }}
.stat-card.review .stat-value {{ color: #b45309; }}
.stat-card.fail {{ border-top-color: #b91c1c; }}
.stat-card.fail .stat-value {{ color: #b91c1c; }}

/* ---------- Report sections ---------- */
.report-section {{
    background: #ffffff;
    border-radius: 12px;
    padding: 22px;
    margin-bottom: 22px;
    box-shadow: 0 2px 12px rgba(15, 23, 42, 0.06);
    border: 1px solid #e2e8f0;
}}
.report-section h2 {{
    color: #0f172a;
    border-bottom: 2px solid #0f766e;
    padding-bottom: 8px;
    margin-bottom: 18px;
    font-size: 1.35em;
    display: flex; align-items: center; gap: 8px;
}}

/* ---------- Distribution cards ---------- */
.dist-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(360px, 1fr));
    gap: 18px;
}}
.dist-card {{
    background: #ffffff;
    border-radius: 10px;
    overflow: hidden;
    box-shadow: 0 3px 12px rgba(15, 23, 42, 0.08);
    border: 1px solid #e2e8f0;
}}
.dist-header {{
    display: flex; justify-content: space-between; align-items: center;
    padding: 12px 16px;
    background: linear-gradient(135deg, #0f172a 0%, #0f766e 100%);
    color: #ffffff;
}}
.dist-title {{ font-size: 0.95em; font-weight: 700; }}
.dist-unique {{
    display: flex; align-items: baseline; gap: 4px;
    background: rgba(255, 255, 255, 0.22);
    padding: 3px 10px; border-radius: 20px; font-size: 0.75em;
}}
.dist-unique-num {{ font-size: 1.3em; font-weight: 800; }}
.dist-body {{ padding: 14px 16px; }}
.dist-row {{ margin-bottom: 10px; }}
.dist-label {{
    font-size: 0.82em; font-weight: 600; color: #334155;
    margin-bottom: 4px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
}}
.dist-bar-track {{ background: #e2e8f0; height: 22px; border-radius: 6px; overflow: hidden; }}
.dist-bar-fill {{
    height: 100%; border-radius: 6px;
    display: flex; align-items: center; justify-content: flex-end;
    padding-right: 8px; min-width: 48px;
    transition: width 0.7s ease;
}}
.dist-bar-count {{
    font-size: 0.7em; font-weight: 700; color: #ffffff;
    text-shadow: 0 1px 2px rgba(0, 0, 0, 0.4);
}}
.dist-empty {{ color: #94a3b8; font-style: italic; font-size: 0.9em;
              text-align: center; padding: 16px 0; }}
.dist-footnote {{
    margin-top: 10px; font-size: 0.72em; color: #b45309;
    background: #fef3c7; padding: 5px 10px; border-radius: 5px;
    border-left: 3px solid #f59e0b;
}}

/* ---------- Controls ---------- */
.controls-bar {{
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
    margin-bottom: 16px; padding: 12px 16px;
    background: #f8fafc; border-radius: 8px; border: 1px solid #e2e8f0;
}}
.search-wrapper {{ position: relative; flex: 1; min-width: 220px; }}
.search-wrapper input {{
    width: 100%; padding: 9px 14px 9px 36px;
    border: 2px solid #cbd5e1; border-radius: 8px;
    font-size: 0.9em; outline: none;
    transition: border-color 0.2s;
}}
.search-wrapper input:focus {{
    border-color: #0f766e; box-shadow: 0 0 0 3px rgba(15, 118, 110, 0.15);
}}
.search-wrapper::before {{
    content: '🔍'; position: absolute; left: 12px; top: 50%;
    transform: translateY(-50%); font-size: 14px;
}}
.filter-pills {{ display: flex; gap: 6px; flex-wrap: wrap; }}
.filter-pill {{
    padding: 7px 14px; border-radius: 20px;
    border: 2px solid #cbd5e1; background: #ffffff;
    color: #475569; cursor: pointer; font-size: 0.82em;
    font-weight: 600; transition: all 0.2s;
}}
.filter-pill:hover {{ background: #f1f5f9; }}
.filter-pill.active {{ background: #0f766e; color: #ffffff; border-color: #0f766e; }}
.filter-pill.active.ecc-filter {{ background: #15803d; border-color: #15803d; }}
.filter-pill.active.non-ecc-filter {{ background: #b91c1c; border-color: #b91c1c; }}
.filter-pill.active.review-filter {{ background: #b45309; border-color: #b45309; }}
.results-counter {{
    font-size: 0.8em; color: #64748b; font-weight: 600; white-space: nowrap;
}}

/* ---------- Main table ---------- */
.table-container {{
    overflow-x: auto; overflow-y: auto; max-height: 700px;
    border-radius: 8px; box-shadow: 0 2px 10px rgba(15, 23, 42, 0.05);
    border: 1px solid #e2e8f0;
}}
table {{ width: 100%; border-collapse: collapse; font-size: 0.82em; }}
thead th {{
    background: linear-gradient(135deg, #0f172a 0%, #1e293b 100%);
    color: #ffffff; padding: 11px 9px; text-align: left;
    position: sticky; top: 0; z-index: 2; cursor: pointer;
    user-select: none; white-space: nowrap; font-weight: 700;
}}
thead th::after {{ content: '⇅'; margin-left: 5px; opacity: 0.45; font-size: 10px; }}
thead th.sorted-asc::after {{ content: '▲'; opacity: 1; }}
thead th.sorted-desc::after {{ content: '▼'; opacity: 1; }}
tbody td {{ padding: 9px 9px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }}
tbody tr:nth-child(even) td {{ background-color: #f8fafc; }}
tbody tr:hover td {{ background-color: #f0fdfa; }}

.col-sample {{ white-space: nowrap; font-weight: 600; }}
.col-small {{ font-size: 0.88em; color: #475569; }}
.col-mlst {{ font-family: 'Consolas', 'Courier New', monospace; }}
.col-num {{ font-variant-numeric: tabular-nums; white-space: nowrap; }}
.col-ecc, .col-warn {{ font-size: 0.85em; }}
.col-warn {{ max-width: 180px; overflow: hidden; text-overflow: ellipsis; }}
.warn-text {{
    background: #fef3c7; color: #92400e;
    padding: 2px 7px; border-radius: 5px; font-size: 0.85em;
    border-left: 2px solid #f59e0b;
}}
.muted {{ color: #94a3b8; }}

/* ---------- Pills ---------- */
.status-pill, .species-pill, .cluster-pill, .conc-pill {{
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    font-size: 0.82em; font-weight: 600; white-space: nowrap;
}}
.status-pill {{ color: #ffffff; }}
.species-pill {{ color: #ffffff; font-style: italic; }}
.cluster-pill {{ color: #ffffff; font-family: 'Consolas', monospace; font-size: 0.78em; }}
.conc-pill {{ background: #ffffff; border: 1.5px solid; font-weight: 700; }}

/* ---------- Legend ---------- */
.legend {{
    display: flex; gap: 16px; align-items: center; flex-wrap: wrap;
    margin-top: 14px; font-size: 0.78em; color: #475569;
}}
.legend-item {{ display: flex; align-items: center; gap: 6px; }}
.legend-swatch {{ width: 14px; height: 14px; border-radius: 3px; }}

/* ---------- Footer ---------- */
.footer {{
    text-align: center; padding: 24px;
    background: linear-gradient(135deg, #0f172a 0%, #1e293b 100%);
    color: #cbd5e1; border-radius: 12px;
    margin-top: 24px; font-size: 0.82em;
}}
.footer strong {{ color: #ffffff; }}
.footer a {{ color: #5eead4; text-decoration: none; font-weight: bold; }}
.timestamp {{ color: #5eead4; font-weight: 700; }}

@media (max-width: 900px) {{
    .header-ascii {{ font-size: 8px; }}
    .controls-bar {{ flex-direction: column; align-items: stretch; }}
    .stats-grid {{ grid-template-columns: repeat(2, 1fr); }}
}}
</style>
</head>
<body>
<div class="container">
    <div class="header">
        <div class="header-ascii">╔════════════════════════════════════════════════╗
║              E N T E R O S C O P E             ║
║   Comprehensive Enterobacter cloacae Complex   ║
║         Species-Level Report v1.0              ║
╚════════════════════════════════════════════════╝</div>
        <h1>ENTEROSCOPE</h1>
        <div class="subtitle">Comprehensive Report · Enterobacter cloacae complex · Species-Level Typing</div>
        <div class="quote-container" id="quoteContainer">
            <div class="quote-text" id="quoteText">"{esc(random_quote['text'])}"</div>
            <div class="quote-author" id="quoteAuthor">— {esc(random_quote['author'])}</div>
        </div>
    </div>

    {missing_banner}
    {concordance_banner}

    <div class="stats-grid">
        <div class="stat-card">
            <div class="stat-value">{total}</div>
            <div class="stat-label">Total Samples</div>
        </div>
        <div class="stat-card">
            <div class="stat-value">{distributions['species']['unique_count']}</div>
            <div class="stat-label">Unique Species</div>
        </div>
        <div class="stat-card">
            <div class="stat-value">{distributions['cluster']['unique_count']}</div>
            <div class="stat-label">hsp60 Clusters</div>
        </div>
        <div class="stat-card">
            <div class="stat-value">{distributions['mlst_st']['unique_count']}</div>
            <div class="stat-label">Unique STs</div>
        </div>
        <div class="stat-card pass">
            <div class="stat-value">{hsp_pass}</div>
            <div class="stat-label">hsp60 Pass</div>
            <div class="stat-sub">{round((hsp_pass/total*100) if total else 0, 1)}% of total</div>
        </div>
        <div class="stat-card review">
            <div class="stat-value">{hsp_review}</div>
            <div class="stat-label">hsp60 Review</div>
            <div class="stat-sub">{round((hsp_review/total*100) if total else 0, 1)}% of total</div>
        </div>
        <div class="stat-card fail">
            <div class="stat-value">{hsp_failed}</div>
            <div class="stat-label">hsp60 Failed</div>
            <div class="stat-sub">{round((hsp_failed/total*100) if total else 0, 1)}% of total</div>
        </div>
        <div class="stat-card pass">
            <div class="stat-value">{mlst_pass}</div>
            <div class="stat-label">MLST Pass</div>
            <div class="stat-sub">{round((mlst_pass/total*100) if total else 0, 1)}% of total</div>
        </div>
        <div class="stat-card">
            <div class="stat-value">{ecc_confirmed}</div>
            <div class="stat-label">ECC Confirmed</div>
        </div>
        <div class="stat-card fail">
            <div class="stat-value">{non_ecc}</div>
            <div class="stat-label">Non-ECC Detected</div>
        </div>
    </div>

    <div class="report-section">
        <h2>🧬 Species &amp; Typing Distributions</h2>
        <div class="dist-grid">
            {dist_species}
            {dist_cluster}
            {dist_clade}
            {dist_concordance}
        </div>
    </div>

    <div class="report-section">
        <h2>🔬 Sample-Level Data</h2>

        <div class="controls-bar">
            <div class="search-wrapper">
                <input type="text" id="tableSearch"
                       placeholder="Search by sample, species, MLST ST, cluster, warnings...">
            </div>
            <div class="filter-pills">
                <button class="filter-pill active" data-filter="all">All ({total})</button>
                <button class="filter-pill ecc-filter" data-filter="ecc">✓ ECC ({ecc_group})</button>
                <button class="filter-pill non-ecc-filter" data-filter="non-ecc">✗ Non-ECC ({non_ecc_group})</button>
                <button class="filter-pill review-filter" data-filter="review">⚠ Review ({review_group})</button>
            </div>
            <span class="results-counter" id="resultsCounter">{total} shown</span>
        </div>

        <div class="table-container">
            <table id="mainTable">
                <thead>
                    <tr>
                        <th>Sample</th>
                        <th>Species</th>
                        <th>Cluster</th>
                        <th>Clade</th>
                        <th>MLST ST</th>
                        <th>MLST</th>
                        <th>hsp60</th>
                        <th>% Identity</th>
                        <th>N50</th>
                        <th>GC</th>
                        <th>Size</th>
                        <th>ECC Confirmed</th>
                        <th>ANI</th>
                        <th>Concordance</th>
                        <th>QC Warnings</th>
                    </tr>
                </thead>
                <tbody>
                    {table_rows}
                </tbody>
            </table>
        </div>

        <div class="legend">
            <div class="legend-item"><span class="legend-swatch" style="background:#15803d;"></span>Pass</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#b45309;"></span>Review</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#b91c1c;"></span>Failed</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#10b981;"></span>E. asburiae (Cluster I)</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#3b82f6;"></span>E. kobei (Cluster II)</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#f97316;"></span>E. hormaechei (Cluster VII)</div>
            <div class="legend-item"><span class="legend-swatch" style="background:#dc2626;"></span>E. cloacae (Cluster XI)</div>
            <div class="legend-item" style="margin-left:auto;">💡 Click any column header to sort</div>
        </div>
    </div>

    <div class="footer">
        <p><strong>ENTEROSCOPE</strong> — Comprehensive Species Report</p>
        <p class="timestamp">Generated: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
        <p><strong>Author:</strong> Brown Beckley | <strong>GitHub:</strong> <a href="https://github.com/bbeckley-hub" target="_blank">bbeckley-hub</a></p>
        <p><strong>Email:</strong> brownbeckley94@gmail.com</p>
        <p><strong>Affiliation:</strong> University of Ghana Medical School — Department of Medical Biochemistry</p>
        <p><em>MLST · hsp60 · FASTA QC — a single species-focused view of the ECC.</em></p>
        <p><em>⭐ Star us on GitHub if you find this tool useful!</em></p>
    </div>
</div>

<script>
const quotes = {json.dumps(SCIENCE_QUOTES)};
const quoteContainer = document.getElementById('quoteContainer');
const quoteText = document.getElementById('quoteText');
const quoteAuthor = document.getElementById('quoteAuthor');

function randomQuote() {{ return quotes[Math.floor(Math.random() * quotes.length)]; }}
function rotateQuote() {{
    quoteContainer.style.opacity = '0';
    setTimeout(() => {{
        const q = randomQuote();
        quoteText.textContent = '"' + q.text + '"';
        quoteAuthor.textContent = '— ' + q.author;
        quoteContainer.style.opacity = '1';
    }}, 500);
}}
setInterval(rotateQuote, 10000);

const table = document.getElementById('mainTable');
const tbody = table.querySelector('tbody');
const allRows = Array.from(tbody.querySelectorAll('tr'));
const searchInput = document.getElementById('tableSearch');
const resultsCounter = document.getElementById('resultsCounter');
const filterPills = document.querySelectorAll('.filter-pill');

let activeFilter = 'all';

function applyFilters() {{
    const term = (searchInput.value || '').toLowerCase().trim();
    let visible = 0;
    allRows.forEach(row => {{
        const text = row.textContent.toLowerCase();
        const group = row.getAttribute('data-concordance-group');
        const matchesText = !term || text.includes(term);
        const matchesFilter = activeFilter === 'all' || group === activeFilter;
        if (matchesText && matchesFilter) {{
            row.style.display = '';
            visible++;
        }} else {{
            row.style.display = 'none';
        }}
    }});
    resultsCounter.textContent = visible + ' shown';
}}

searchInput.addEventListener('input', applyFilters);

filterPills.forEach(pill => {{
    pill.addEventListener('click', () => {{
        filterPills.forEach(p => p.classList.remove('active'));
        pill.classList.add('active');
        activeFilter = pill.getAttribute('data-filter');
        applyFilters();
    }});
}});

const headers = table.querySelectorAll('th');
headers.forEach((th, idx) => {{
    th.addEventListener('click', () => {{
        const isAsc = th.classList.contains('sorted-asc');
        headers.forEach(h => h.classList.remove('sorted-asc', 'sorted-desc'));
        const sorted = allRows.slice().sort((a, b) => {{
            const aText = a.children[idx].textContent.trim();
            const bText = b.children[idx].textContent.trim();
            const aNum = parseFloat(aText.replace(/[^0-9.\\-]/g, ''));
            const bNum = parseFloat(bText.replace(/[^0-9.\\-]/g, ''));
            const bothNum = !isNaN(aNum) && !isNaN(bNum);
            if (bothNum) return isAsc ? bNum - aNum : aNum - bNum;
            return isAsc ? bText.localeCompare(aText) : aText.localeCompare(bText);
        }});
        sorted.forEach(r => tbody.appendChild(r));
        th.classList.add(isAsc ? 'sorted-desc' : 'sorted-asc');
    }});
}});
</script>
</body>
</html>'''

        with open(output_file, 'w', encoding='utf-8') as f:
            f.write(html)
        print("   ✓ HTML report generated successfully")
        return True
    except Exception as e:
        print(f"   ✗ Error generating HTML: {e}")
        import traceback
        traceback.print_exc()
        return False


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    parser = argparse.ArgumentParser(
        description='Enteroscope Comprehensive Report Generator',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
All input files are OPTIONAL. The report is built from whatever is
available in the target directory. Missing files simply produce 'Not Assigned'
in the corresponding columns.

Recognised input files (in the target directory):
  • mlst_summary.tsv
  • hsp60_summary.tsv
  • FASTA_QC_summary.tsv
        """
    )
    parser.add_argument('--dir', '-d', default=None,
                        help='Directory containing the summary TSVs (default: current directory)')
    parser.add_argument('--prefix', '-p', default='enteroscope_comprehensive_report',
                        help='Output filename prefix (default: enteroscope_comprehensive_report)')
    args = parser.parse_args()

    print("\n" + "=" * 62)
    print("ENTEROSCOPE COMPREHENSIVE REPORT GENERATOR")
    print("=" * 62)

    target_dir = Path(args.dir).resolve() if args.dir else Path.cwd()
    if not target_dir.exists() or not target_dir.is_dir():
        print(f"❌ Error: directory does not exist: {target_dir}")
        sys.exit(1)

    print(f"📂 Working directory: {target_dir}")

    resolved = {key: (target_dir / fname) for key, fname in INPUT_FILES.items()}
    present = {k: p for k, p in resolved.items() if p.exists()}
    missing = {k: p for k, p in resolved.items() if not p.exists()}

    print("\n🔎 Input file check:")
    for key, fname in INPUT_FILES.items():
        mark = "✓" if key in present else "•"
        status = "found" if key in present else "missing (columns → 'Not Assigned')"
        print(f"   {mark} {fname:<30s} — {status}")

    if not present:
        print("\n❌ No recognised input files were found — nothing to report.")
        print("   Expected at least one of:")
        for fname in INPUT_FILES.values():
            print(f"     • {fname}")
        sys.exit(1)

    mlst_data  = load_mlst_data(present['mlst'])   if 'mlst'  in present else {}
    hsp60_data = load_hsp60_data(present['hsp60']) if 'hsp60' in present else {}
    qc_data    = load_qc_data(present['qc'])       if 'qc'    in present else {}

    combined = combine_data(mlst_data, hsp60_data, qc_data)
    if not combined:
        print("\n❌ No samples were found in any of the available files.")
        sys.exit(1)

    distributions = compute_distributions(combined)
    missing_sources = [(k, INPUT_FILES[k]) for k in missing]

    prefix = args.prefix
    tsv_ok  = generate_tsv_report(combined, target_dir / f"{prefix}.tsv")
    json_ok = generate_json_report(combined, distributions, missing_sources,
                                   target_dir / f"{prefix}.json")
    html_ok = generate_html_report(combined, distributions, missing_sources,
                                   target_dir / f"{prefix}.html")

    print("\n" + "=" * 62)
    if tsv_ok and json_ok and html_ok:
        print("✅ COMPREHENSIVE REPORT GENERATED SUCCESSFULLY!")
        print("=" * 62)
        print(f"📁 Reports saved in: {target_dir}")
        print(f"   • {prefix}.html  (interactive HTML report)")
        print(f"   • {prefix}.json  (JSON data + distributions)")
        print(f"   • {prefix}.tsv   (TSV data)")
        print(f"📊 Summary: {len(combined)} samples")
        print(f"🧬 Unique species: {distributions['species']['unique_count']}, "
              f"clusters: {distributions['cluster']['unique_count']}, "
              f"MLST STs: {distributions['mlst_st']['unique_count']}")
        n_ecc = sum(1 for d in combined if d['concordance'] in
                    ('Confirmed ECC', 'Consistent ECC', 'hsp60 ECC (MLST failed)'))
        n_non = sum(1 for d in combined if d['concordance'] in
                    ('Non-ECC', 'Likely non-ECC'))
        print(f"🦠 ECC: {n_ecc}, Non-ECC / review: {len(combined) - n_ecc}")
        if missing_sources:
            print("⚠️  Missing sources (columns shown as 'Not Assigned'):")
            for key, fname in missing_sources:
                print(f"     • {fname}")
    else:
        print("❌ Some reports failed to generate")
    print("=" * 62)


if __name__ == "__main__":
    main()
