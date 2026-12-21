"""Check a local replay against the revision plot inputs, not just row counts."""
import argparse
from pathlib import Path

import pandas as pd

TABLES = Path(__file__).resolve().parents[1] / 'figures' / 'Supplementary_Tables'
CPTAC = ['cancer', 'program', 'comparison_layer']


def table(name):
    return pd.read_csv(TABLES / (name + '.tsv'), sep='\t')


def verify(label, actual, expected, keys, n, cols=None):
    if len(actual) != n or len(expected) != n:
        raise ValueError(f'{label}: expected {n} rows, got {len(actual)}, {len(expected)}')
    left = actual.set_index(keys).sort_index()
    right = expected.set_index(keys).sort_index()
    if not left.index.is_unique or not right.index.is_unique:
        raise ValueError(f'{label}: duplicate keys')
    cols = list(left) if cols is None else cols
    pd.testing.assert_frame_equal(left[cols], right[cols], check_dtype=False,
                                  check_exact=False, rtol=1e-9, atol=1e-12, obj=label)
    print(f'PASS: {label}, {n} rows; {len(cols)} fields + keys')


def cptac(out):
    def read(name):
        return pd.read_csv(out / (name + '.tsv'), sep='\t')

    verify('Primary correlations', read('baseline_reproduction'), table('primary_correlations'),
           CPTAC, 160, ['complete_pair_n', 'spearman_rho'])
    adj = read('partial_spearman')
    if len(adj) != 800 or (adj.status == 'not_evaluable').sum() != 155:
        raise ValueError('Unexpected model grid')
    verify('S10', adj[adj.status == 'evaluable'], table('partial_spearman'),
           CPTAC + ['model'], 645)
    summary = read('composition_overall').rename(columns={
        'evaluable': 'comparisons', 'before': 'same_case_median', 'after': 'adjusted_median',
        'positive_q05': 'positive_q_lt_005'})
    verify('S10 summary', summary, table('S10_Model_Summary'), ['comparison_layer', 'model'], 10,
           ['comparisons', 'same_case_median', 'adjusted_median', 'median_delta', 'positive', 'positive_q_lt_005'])
    for name, keys, n in [
        ('matched_layers', ['cancer', 'program_label', 'model'], 150),
        ('purity_tertiles', CPTAC + ['tertile'], 480),
        ('synchronized_bootstrap', ['analysis', 'quantity', 'model'], 19),
    ]:
        verify(name, read(name), table(name), keys, n)
    support = read('gene_support').rename(columns={'status': 'original_status'})
    genes = read('shared_gene_sensitivity').merge(
        support, on=CPTAC + ['program_label'], validate='many_to_one')
    verify('S15', genes, table('gene_coverage_sensitivity'), CPTAC + ['scheme'], 320)
    verify('S16', read('heterogeneity_reweighted'), table('heterogeneity_sensitivity'),
           ['comparison_layer', 'program'], 14)


def matching(out):
    tab = table('matching_sensitivity')
    verify('S14 matching', pd.read_csv(out / 'matching_sensitivity.tsv', sep='\t'),
           tab[tab.analysis=='case_matching'], CPTAC+['rule'], 640)
    verify('S14 RNA fit', pd.read_csv(out/'standardization/CPTAC_STANDARDIZATION_COMPARISON_RC4.csv'),
           tab[tab.analysis=='rna_standardization'], CPTAC+['standardization_scheme'], 480)


def apollo(out):
    tab = table('apollo_sensitivity')
    # Unfiltered rows have no threshold, so a mixed TSV infers floats.
    coverage = tab[tab.analysis=='coverage_sensitivity'].copy()
    thresholds = coverage['minimum_effective_genes']
    if not thresholds.isin([2, 3]).all():
        raise ValueError('Unknown APOLLO threshold')
    coverage['minimum_effective_genes'] = thresholds.astype(int)
    verify('S17 schemes', pd.read_csv(out/'apollo/apollo_sensitivity_results.csv'),
           tab[tab.analysis=='scheme_sensitivity'], ['program','comparison_layer','scheme'], 48)
    verify('S17 coverage', pd.read_csv(out/'apollo/APOLLO_MIN_EFFECTIVE_GENES.csv'),
           coverage, ['program','scheme','minimum_effective_genes'], 48)


def spatial(out):
    verify('S9b', pd.read_csv(out/'spatial/SPATIAL_SAMPLE_LEVEL_CONTRASTS_RC4.csv'),
           table('S9b_Spatial_Sample_Level_Contrasts'), ['signature','contrast','sample_id'], 96)


def crc(out):
    verify('S18', pd.read_csv(out/'crc/SCRNA_WITHIN_SOURCE_REGISTRY_RC4.csv'),
           table('single_cell_contrasts'), ['source_id','cancer_code','program','contrast'], 336)


if __name__ == '__main__':
    checks = {fn.__name__:fn for fn in (cptac, matching, apollo, spatial, crc)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output_dir', type=Path)
    parser.add_argument('--only', choices=list(checks))
    args = parser.parse_args()
    for name, fn in checks.items():
        if args.only is None or name == args.only:
            fn(args.output_dir)
