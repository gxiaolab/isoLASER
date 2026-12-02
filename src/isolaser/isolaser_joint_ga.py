#!/usr/bin/env python
"""
isoLASER joint analysis across samples.

For every heterozygous SNV and exonic part, combine the per-sample allelic
exon-inclusion counts from the isoLASER mutual-information (mi) summaries and test
for allele-linked splicing:

  * combined AMI     adjusted mutual information between allele and exon inclusion,
                     on coverage-normalized counts pooled across samples
  * label / p_AMI    AMI compared with the null polyfits / normal fits (glm/*.pickle)
  * GEE p-value      read-level logistic GEE (incl ~ allele), clustered by sample
  * slope            weighted regression of PSI on allelic balance across samples

Usage:
  isolaser_joint -i fofn.tsv -o out.tsv -v group.vcf.gz -t transcript_db [-p 8] [-c chr21]
"""

import logging
import multiprocessing as mp
import os
import pickle
import re
import sys
import warnings
from collections import defaultdict
from optparse import OptionParser

import HTSeq
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import tabix
import vcf
from scipy.stats import norm
from sklearn.metrics import adjusted_mutual_info_score

warnings.filterwarnings("ignore")


# --------------------------------------------------------------------------- constants
SNP_PATTERN = re.compile(r'^(chr[\w]+):(\d+):([\w]+)>([\w]+)$')
GIV_PATTERN = re.compile(r'^(chr[\w]+):\[(\d+),(\d+)\)/([+-\.])$')

# allelic_counts column order in the mi files: allele (REF/ALT) x exon part (e/i)
HAP_COLS = ["REF_e", "REF_i", "ALT_e", "ALT_i"]

MI_HEADER = ["chrom", "start", "end", "strand", "Gene_name", "Linkage_Type", "PG",
             "AMI", "chi_p", "Cov", "PSI", "AR", "allelic_counts", "label", "Delta_PSI"]

SAMPLE_FORMAT = "GT:AB:PSI:AMI:DP"
MISSING_SAMPLE = ".:.:.:.:."

PSEUDOCOUNT = 0.05
MIN_SAMPLES_GEE = 5        # samples needed to fit the GEE / slope
MIN_VAR_GEE = 0.005        # min variance of AB and PSI across samples for the GEE / slope
LOG_FORMAT = '%(asctime)s - %(levelname)s - %(message)s'


# --------------------------------------------------------------------------- inputs
def get_genes_from_gtf(transcript_db, region_chrom=None, region_start=None, region_end=None):
    """{gene_id_gene_name: (chrom, start, end, strand)} from <transcript_db>/GeneList.tsv,
    optionally restricted to a chromosome or a chromosome region."""
    df = pd.read_csv(f'{transcript_db}/GeneList.tsv', sep='\t', header=None,
                     names=['gene_id', 'gene_name', 'gi_interval'])
    genes = {}
    for row in df.itertuples():
        match = GIV_PATTERN.match(row.gi_interval)
        assert match, f"Unrecognized gene interval: {row.gi_interval}"

        chrom, start, end, strand = match.groups()
        start, end = int(start), int(end)

        if region_chrom is not None:
            if chrom != region_chrom:
                continue
            if region_start is not None and region_end is not None \
                    and not (start < region_end and end > region_start):
                continue
        genes[f"{row.gene_id}_{row.gene_name}"] = (chrom, start, end, strand)
    return genes


def read_mi(mi_handles, gene_id, gene_coords):
    """Collect the 'VAR' linkage records of one gene from every sample's mi file.

    Returns an HTSeq GenomicArrayOfSets keyed by variant position; each step holds
    tuples (sample, exonic_part, REF, ALT, AMI, hap_counts)."""
    chrom, start, end, strand = gene_coords
    ga = HTSeq.GenomicArrayOfSets([chrom], stranded=True)

    for sample, mi_tabix in mi_handles.items():
        try:
            records = mi_tabix.query(chrom, int(start), int(end))
        except Exception as e:
            logging.warning(f"Exception querying mi file of {sample}: {e} {gene_coords}")
            continue

        mi = pd.DataFrame(list(records), columns=MI_HEADER)
        mi = mi[(mi['Gene_name'] == gene_id) & (mi['Linkage_Type'] == 'VAR')]

        for row in mi.itertuples():
            snv_match = SNP_PATTERN.match(row.PG)
            blk_match = GIV_PATTERN.match(row.PG)

            if snv_match:
                var_chrom, var_pos, ref, alt = snv_match.groups()
                iv = HTSeq.GenomicInterval(var_chrom, int(var_pos) - 1, int(var_pos), strand)
            elif blk_match:
                var_chrom, var_start, var_end, _ = blk_match.groups()
                ref, alt = "REF", "REF"
                iv = HTSeq.GenomicInterval(var_chrom, int(var_start), int(var_end), strand)
            else:
                continue

            exonic_part = f"{chrom}:{row.start}-{row.end}:{row.strand}"
            hap_counts = tuple(map(int, row.allelic_counts.split(';')))
            ga[iv] += (sample, exonic_part, ref, alt, float(row.AMI), hap_counts)

    return ga


# --------------------------------------------------------------------------- statistics
def build_hapmat(sample_dict):
    """One row per sample: allelic counts plus N, AC, AB, PSI and coverage scale factor SF."""
    rows = [[sm, ref, alt, ami, *hap_counts]
            for sm, (ref, alt, ami, hap_counts) in sample_dict.items()]
    hapmat = pd.DataFrame(rows, columns=["sample", "REF", "ALT", "AMI"] + HAP_COLS)

    hapmat['N'] = hapmat[HAP_COLS].sum(axis=1)
    hapmat['AC'] = hapmat['ALT_e'] + hapmat['ALT_i']
    hapmat['AB'] = (hapmat['AC'] + PSEUDOCOUNT) / (hapmat['N'] + PSEUDOCOUNT)
    hapmat['PSI'] = (hapmat['REF_i'] + hapmat['ALT_i'] + PSEUDOCOUNT) / (hapmat['N'] + PSEUDOCOUNT)
    cov = hapmat['N'].to_numpy(dtype=float)
    hapmat['SF'] = cov.mean() / cov        # scales every sample to the mean coverage


    shared = hapmat[hapmat['REF'] == 'REF']
    real   = hapmat[hapmat['REF'] != 'REF']

    hapmats = []

    for (r, a), sub in real.groupby(['REF', 'ALT']):
        reads = pd.concat([sub, shared], ignore_index=True)
        # replace 'REF' placeholder with r 
        reads.loc[reads['REF'] == 'REF', 'REF'] = r
        reads.loc[reads['ALT'] == 'REF', 'ALT'] = a
        hapmats.append([r, a, reads])

    return hapmats


def expand_reads(hapmat):
    """One row per read: sample, allele (REF/ALT) and incl (1 = 'i' part, 0 = 'e' part)."""
    counts = hapmat[["REF_i", "REF_e", "ALT_i", "ALT_e"]].to_numpy(dtype=int).ravel()
    n_samples = len(hapmat)
    return pd.DataFrame({
        "sample": np.repeat(np.repeat(hapmat["sample"].to_numpy(), 4), counts),
        "allele": np.repeat(np.tile(["REF", "REF", "ALT", "ALT"], n_samples), counts),
        "incl":   np.repeat(np.tile([1, 0, 1, 0], n_samples), counts),
    })


def gee_allele_test(reads):
    """Read-level logistic GEE (incl ~ allele), exchangeable correlation within sample.
    Returns the p-values of all model terms."""
    tmp_reads = reads.copy()
    model = smf.gee("incl ~ allele", "sample", tmp_reads,
                    family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable())
    model = model.fit()
    # check all the pvalues with name starting with allele[T.
    
    allele_pvalues = [v for k, v in model.pvalues.items() if k.startswith('allele[T.')]

    if not allele_pvalues:
        return np.nan

    return min(allele_pvalues)


def get_sqtl_slope(hapmat):
    """Slope of PSI vs allelic balance across samples, weighted by log10 coverage."""
    data = hapmat[np.isfinite(hapmat[['AB', 'PSI', 'N']]).all(axis=1)]
    if len(data) < 2 or data['AB'].nunique() < 2:      # need >= 2 distinct x values
        return np.nan
    try:
        slope, _ = np.polyfit(data['AB'], data['PSI'], 1, w=np.log10(data['N'] + 1))
        return slope
    except np.linalg.LinAlgError:
        return np.nan


def calculate_ami(hapmat, min_n_obs=10):
    """AMI between allele and exon part on coverage-normalized counts pooled over samples.

    Each sample's counts are scaled by SF, rounded and summed into a 2x2 table
    (rows REF/ALT, columns e/i). Returns
    (AMI, delta_psi (ref - alt), combined_psi, combined_ar, combined_cov);
    the first four are NaN if either allele has fewer than min_n_obs reads."""
    hm = hapmat[np.isfinite(hapmat["SF"])]           # drops samples with N == 0
    counts = hm[HAP_COLS].to_numpy(dtype=float)
    sf = hm["SF"].to_numpy(dtype=float)
    table = np.round(counts * sf[:, None]).astype(int).sum(axis=0).reshape(2, 2)
    combined_cov = int(table.sum())

    hap_cov = table.sum(axis=1)       # REF, ALT
    part_cov = table.sum(axis=0)      # e, i

    if not np.all(hap_cov >= min_n_obs):
        return np.nan, np.nan, np.nan, np.nan, combined_cov

    # one (allele, part) label pair per read, built directly from the 2x2 table
    flat = table.ravel()              # REF_e, REF_i, ALT_e, ALT_i
    allele = np.repeat([0, 0, 1, 1], flat)
    part = np.repeat([0, 1, 0, 1], flat)
    ami = adjusted_mutual_info_score(allele, part) * np.log(2)

    psi = table[:, 0] / hap_cov
    delta_psi = psi[0] - psi[1]
    combined_psi = part_cov[0] / part_cov.sum()
    combined_ar = hap_cov[0] / hap_cov.sum()

    return ami, delta_psi, combined_psi, combined_ar, combined_cov


def get_ami_cutoffs(polyfits, normalfits, cov, delta_psi, test_ami):
    """Label (trans / amb / cis) from the null AMI quantile fits, and a p-value from the
    normal fit of the coverage bin that contains cov."""
    log10cov = np.log10(cov)

    label = 'trans'
    for quantile, ami_label in [(0.95, 'amb'), (0.99, 'cis')]:
        ami_cutoff = np.mean([func(log10cov) for func in polyfits[quantile].values()])
        if test_ami > ami_cutoff:
            label = ami_label
        else:
            break

    if np.isnan(test_ami):
        label = np.nan

    min_cov, max_cov, n_bins = normalfits[0][0], normalfits[-1][0], len(normalfits)
    log10cov = round(log10cov, 3)
    if log10cov <= min_cov:
        idx, log10cov = 0, min_cov
    elif log10cov >= max_cov:
        idx, log10cov = n_bins - 1, max_cov
    else:
        idx = int((log10cov - min_cov) * n_bins / (max_cov - min_cov))

    p = np.nan
    for mu_cov, std_cov, mu_ami, std_ami, _, _ in normalfits[max(idx - 3, 0): idx + 3]:
        mu_cov, std_cov = round(mu_cov, 3), round(std_cov, 3)
        if mu_cov - std_cov <= log10cov <= mu_cov + std_cov:
            p = 1 - norm.cdf(test_ami, mu_ami, std_ami)
            break

    return label, p


# --------------------------------------------------------------------------- per-gene worker
# Read-only state, set once per worker process by _init_worker (file handles can't be
# pickled, and this avoids re-sending the large inputs with every gene).
_WORKER = {}


def _init_worker(fofn_df, polyfits, normalfits, vcf_file):
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    _WORKER["samples"] = list(fofn_df.sm.unique())
    _WORKER["mi_handles"] = {row.sm: tabix.open(row.mi) for row in fofn_df.itertuples()}
    _WORKER["polyfits"] = polyfits
    _WORKER["normalfits"] = normalfits
    _WORKER["vcf"] = vcf.Reader(filename=vcf_file)


def format_sample_values(hapmat, samples):
    """GT:AB:PSI:AMI:DP for every sample (in header order); missing samples -> '.'."""
    values = {row.sample: f"{row.GT}:{row.AB:.3f}:{row.PSI:.3f}:{row.AMI:.3f}:{row.N}"
              for row in hapmat.itertuples(index=False)}
    return [values.get(sm, MISSING_SAMPLE) for sm in samples]


def process_gene(item):
    """Output lines (tab-separated, no newline) for one gene; [] if the gene fails."""
    gene, gene_coords = item
    chrom, start, end, _ = gene_coords
    samples = _WORKER["samples"]
    lines = []

    # VCF records of this gene, by position (same coordinate offset as the HTSeq steps)
    try:
        vcf_by_pos = {(rec.start - 1, rec.REF, str(rec.ALT[0])): rec for rec in _WORKER["vcf"].fetch(chrom, start, end)}
    except ValueError:      # contig not in the VCF
        return lines

    try:
        exonic_parts = read_mi(_WORKER["mi_handles"], gene, gene_coords)

        for variant, entries in exonic_parts.steps():
            if not entries or variant.length > 1:
                continue

            by_part = defaultdict(lambda: defaultdict(dict))        # exonic_part -> sample -> values
            
            for sm, exonic_part, ref, alt, ami, hap_counts in entries:
                by_part[exonic_part][sm] = (ref, alt, ami, hap_counts)

            for exonic_part, sample_dict in by_part.items():
                if len(sample_dict) < 2:
                    continue

                hapmats = build_hapmat(sample_dict)

                for var_REF, var_ALT, hapmat in hapmats:

                    # uninformative if every sample is (near) homozygous for the same allele
                    if hapmat['AB'].max() < 0.05 or hapmat['AB'].min() > 0.95:
                        continue

                    var_record = vcf_by_pos.get((variant.start, var_REF, var_ALT))
                    if var_record is None:
                        continue

                    variant_id = f"{var_record.CHROM}:{var_record.POS}:{var_record.REF}>{var_record.ALT[0]}"

                    hapmat['GT'] = [var_record.genotype(sm).data.GT for sm in hapmat['sample']]
                    
                    assert set(hapmat['REF']) <= {var_REF, 'REF'}, \
                        f"Unexpected REF alleles at {variant_id} {set(hapmat['REF'])}"
                    assert set(hapmat['ALT']) <= {var_ALT, 'REF'}, \
                        f"Unexpected ALT alleles at {variant_id} {set(hapmat['ALT'])}"

                    # across-sample tests need enough samples and variation in AB and PSI
                    if (len(hapmat) >= MIN_SAMPLES_GEE
                            and hapmat['AB'].var() > MIN_VAR_GEE
                            and hapmat['PSI'].var() > MIN_VAR_GEE):
                        p_gee = gee_allele_test(expand_reads(hapmat))
                        slope = get_sqtl_slope(hapmat)
                    else:
                        p_gee, slope = np.nan, np.nan

                    ami, delta_psi, combined_psi, combined_ar, combined_cov = calculate_ami(hapmat)
                    
                    if combined_ar < 0.05 or combined_ar > 0.95 or combined_psi < 0.05  or combined_psi > 0.95:
                        continue

                    if np.isnan(ami):
                        continue

                    label, p_ami = get_ami_cutoffs(_WORKER["polyfits"], _WORKER["normalfits"],
                                                combined_cov, delta_psi, ami)

                    fields = [gene, variant_id, exonic_part, f"{ami:.3f}", label,
                            f"{delta_psi:.3f}", combined_cov, SAMPLE_FORMAT,
                            *format_sample_values(hapmat, samples),
                            f"{slope:.3f}", f"{combined_psi:.3f}", f"{combined_ar:.3f}",
                            f"{p_ami:.2e}", f"{p_gee:.2e}"]
                    lines.append('\t'.join(map(str, fields)))

    except Exception:
        # one bad gene (e.g. GEE failing to converge) should not stop the run
        logging.exception(f"Gene {gene} failed; skipped")
        return []

    return lines


def output_header(samples):
    return "\t".join(["Gene_name", "variant", "exonic_part", "combined_AMI", "label",
                      "delta_psi(ref-alt)", "COV", "FORMAT", *samples,
                      "Slope", "PSI", "AR", "p_AMI", "p_GEE"])


# --------------------------------------------------------------------------- main
def parse_args():
    usage = "isolaser_joint -i <fofn.tsv> -o <out.tsv> -v <vcf.gz> -t <transcript_db> [-p N] [-c chrom]"
    parser = OptionParser(usage=usage)
    parser.add_option("-i", dest="fofn",
                      help="File of filenames from isolaser (no header). Columns: sm, mi, vcf")
    parser.add_option("-o", dest="outf", help="Output file for merged results")
    parser.add_option("-v", dest="vcf",
                      help="VCF merged from all samples in the group (bgzipped + tabix-indexed)")
    parser.add_option("-t", dest="transcript_db", help="Transcript database directory")
    parser.add_option("-p", dest="n_proc", type="int", default=1,
                      help="Number of worker processes (default 1)")
    parser.add_option("-c", dest="chrom", default=None,
                      help="Only process genes on this chromosome (default: all)")
    options, _ = parser.parse_args()

    missing = [flag for flag, val in [("-i", options.fofn), ("-o", options.outf),
                                      ("-v", options.vcf), ("-t", options.transcript_db)]
               if val is None]
    if missing:
        parser.error(f"missing required option(s): {', '.join(missing)}")
    return options


def main():
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    logging.info("CMD = " + " ".join(sys.argv))
    options = parse_args()

    package_path = os.path.realpath(os.path.dirname(__file__))
    with open(f'{package_path}/glm/ami_testing.polyfits.pickle', 'rb') as f:
        polyfits = pickle.load(f)
    with open(f'{package_path}/glm/mi_testing.normalfits.pickle', 'rb') as f:
        normalfits = pickle.load(f)

    genes = list(get_genes_from_gtf(options.transcript_db, region_chrom=options.chrom).items())
    logging.info(f"Loaded {len(genes):,} genes from transcript DB")

    fofn_df = pd.read_table(options.fofn, header=None, names=["sm", "mi", "vcf"], sep="\t")
    samples = list(fofn_df.sm.unique())

    # every fofn sample must be genotyped in the VCF
    missing_samples = set(samples) - set(vcf.Reader(filename=options.vcf).samples)
    if missing_samples:
        logging.error(f"VCF is missing samples: {', '.join(sorted(missing_samples))}")
        sys.exit(1)

    init_args = (fofn_df, polyfits, normalfits, options.vcf)
    with mp.Pool(options.n_proc, initializer=_init_worker, initargs=init_args) as pool, \
            open(options.outf, 'w') as outf:
        outf.write(output_header(samples) + '\n')
        # imap keeps gene order in the output
        for g_i, lines in enumerate(pool.imap(process_gene, genes, chunksize=16), 1):
            for line in lines:
                outf.write(line + '\n')
            if g_i % 100 == 0:
                logging.info(f"{g_i:,}/{len(genes):,} genes processed")

    logging.info("Done")


if __name__ == "__main__":
    main()
