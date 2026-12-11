#!/usr/bin/env python3
"""
regenotype_heterozygotes_by_allele_balance.py

Reclassify ONLY originally heterozygous genotypes using a two-sided exact
binomial test under H0: alternate-allele probability p = 0.5.

Rules (default alpha=0.05):
- Only original GTs 0/1, 1/0, 0|1, or 1|0 are evaluated.
- If REF+ALT AD depth < min_depth, keep the original genotype.
- If binomial-test P >= alpha, keep the original heterozygous GT.
- If P < alpha:
    * AB < 0.5 -> reclassify as 0/0
    * AB > 0.5 -> reclassify as 1/1
- Original homozygous genotypes and missing/other genotypes are unchanged.
- Only GT is modified; all other FORMAT values are preserved.

Note: A significant departure from AB=0.5 indicates allelic imbalance; it does
not by itself prove that the genotype is homozygous. Review QC assumptions and
compare downstream results before/after re-genotyping.

Usage:
  python regenotype_heterozygotes_by_allele_balance.py -i input.vcf.gz -o output.vcf.gz \
      --alpha 0.05 --min-depth 10
"""

import argparse
import gzip
import sys
from scipy.stats import binomtest

HETEROZYGOUS_GTS = {"0/1", "1/0", "0|1", "1|0"}


def open_text(path, mode):
    """Open plain-text or gzip-compressed VCF files."""
    if path.endswith(".gz"):
        return gzip.open(path, mode + "t")
    return open(path, mode, encoding="utf-8")


def parse_ad(ad_str):
    """
    Return (ref_count, alt_count) from AD for a biallelic site.
    Return (None, None) if AD is missing or invalid.
    """
    if ad_str in (".", ""):
        return None, None

    parts = ad_str.split(",")
    if len(parts) != 2:
        # This script is intended for biallelic sites only.
        return None, None

    try:
        ref_count, alt_count = int(parts[0]), int(parts[1])
    except ValueError:
        return None, None

    if ref_count < 0 or alt_count < 0:
        return None, None

    return ref_count, alt_count


def classify_heterozygote(ref_count, alt_count, alpha=0.05, min_depth=10):
    """Return (new_gt_or_None, allele_balance, pvalue, reason)."""
    depth = ref_count + alt_count

    if depth < min_depth:
        return None, None, None, f"low_depth:{depth}"

    if depth == 0:
        return None, None, None, "zero_depth"

    allele_balance = alt_count / depth
    pvalue = binomtest(
        alt_count,
        n=depth,
        p=0.5,
        alternative="two-sided"
    ).pvalue

    if pvalue >= alpha:
        return None, allele_balance, pvalue, (
            f"heterozygote_retained:p={pvalue:.6g}:AB={allele_balance:.3f}"
        )

    if allele_balance < 0.5:
        return "0/0", allele_balance, pvalue, (
            f"reclassified_hom_ref:p={pvalue:.6g}:AB={allele_balance:.3f}"
        )

    if allele_balance > 0.5:
        return "1/1", allele_balance, pvalue, (
            f"reclassified_hom_alt:p={pvalue:.6g}:AB={allele_balance:.3f}"
        )

    # With AB exactly 0.5, the two-sided p-value should not be significant.
    return None, allele_balance, pvalue, (
        f"heterozygote_retained:p={pvalue:.6g}:AB={allele_balance:.3f}"
    )


def regenotype_vcf(input_vcf, output_vcf, alpha=0.05, min_depth=10):
    stats = {
        "variant_records": 0,
        "sample_genotypes_seen": 0,
        "original_heterozygotes": 0,
        "heterozygotes_tested": 0,
        "heterozygotes_retained": 0,
        "to_hom_ref": 0,
        "to_hom_alt": 0,
        "low_depth_het": 0,
        "missing_or_invalid_ad_het": 0,
        "original_nonheterozygotes_unchanged": 0,
        "genotype_changes": 0,
    }

    print(f"Input VCF          : {input_vcf}")
    print(f"Output VCF         : {output_vcf}")
    print(f"Significance level : alpha = {alpha}")
    print(f"Minimum AD depth   : {min_depth}")
    print("Test               : two-sided exact binomial test, H0: p_alt = 0.5")
    print("Scope              : originally heterozygous GTs only")
    print("-" * 60)

    with open_text(input_vcf, "r") as inp, open_text(output_vcf, "w") as out:
        for line in inp:
            if line.startswith("#"):
                out.write(line)
                continue

            stats["variant_records"] += 1
            fields = line.rstrip("\n").split("\t")

            # VCF records without sample columns, or malformed records, pass through.
            if len(fields) < 10:
                out.write(line)
                continue

            format_cols = fields[8].split(":")
            if "GT" not in format_cols or "AD" not in format_cols:
                out.write(line)
                continue

            gt_idx = format_cols.index("GT")
            ad_idx = format_cols.index("AD")
            new_sample_fields = []

            for sample in fields[9:]:
                stats["sample_genotypes_seen"] += 1

                if sample in (".", ""):
                    new_sample_fields.append(sample)
                    continue

                sample_parts = sample.split(":")
                original_gt = (
                    sample_parts[gt_idx]
                    if len(sample_parts) > gt_idx
                    else "."
                )

                # Critical safeguard: do not alter original homozygotes,
                # missing calls, or genotypes other than standard biallelic hets.
                if original_gt not in HETEROZYGOUS_GTS:
                    stats["original_nonheterozygotes_unchanged"] += 1
                    new_sample_fields.append(sample)
                    continue

                stats["original_heterozygotes"] += 1

                if len(sample_parts) <= ad_idx:
                    stats["missing_or_invalid_ad_het"] += 1
                    new_sample_fields.append(sample)
                    continue

                ref_count, alt_count = parse_ad(sample_parts[ad_idx])
                if ref_count is None or alt_count is None:
                    stats["missing_or_invalid_ad_het"] += 1
                    new_sample_fields.append(sample)
                    continue

                new_gt, ab, pvalue, reason = classify_heterozygote(
                    ref_count,
                    alt_count,
                    alpha=alpha,
                    min_depth=min_depth
                )

                if pvalue is None:
                    if reason.startswith("low_depth"):
                        stats["low_depth_het"] += 1
                    new_sample_fields.append(sample)
                    continue

                stats["heterozygotes_tested"] += 1

                if new_gt is None:
                    stats["heterozygotes_retained"] += 1
                    # Preserve the original GT, including phase notation.
                    new_sample_fields.append(sample)
                    continue

                # Significant allelic imbalance: change GT only; preserve AD
                # and all other FORMAT fields exactly as provided.
                if len(sample_parts) > gt_idx:
                    sample_parts[gt_idx] = new_gt
                new_sample_fields.append(":".join(sample_parts))

                if new_gt != original_gt:
                    stats["genotype_changes"] += 1
                    if new_gt == "0/0":
                        stats["to_hom_ref"] += 1
                    elif new_gt == "1/1":
                        stats["to_hom_alt"] += 1

            fields[9:] = new_sample_fields
            out.write("\t".join(fields) + "\n")

    print("\n" + "=" * 60)
    print("BINOMIAL RE-GENOTYPING SUMMARY")
    print("=" * 60)
    print(f"Variant records processed              : {stats['variant_records']}")
    print(f"Sample genotype entries seen           : {stats['sample_genotypes_seen']}")
    print(f"Originally heterozygous genotypes      : {stats['original_heterozygotes']}")
    print(f"Heterozygotes tested (depth >= {min_depth}) : {stats['heterozygotes_tested']}")
    print(f"Heterozygotes retained (P >= alpha)    : {stats['heterozygotes_retained']}")
    print(f"Reclassified to 0/0                    : {stats['to_hom_ref']}")
    print(f"Reclassified to 1/1                    : {stats['to_hom_alt']}")
    print(f"Low-depth heterozygotes skipped        : {stats['low_depth_het']}")
    print(f"Heterozygotes with missing/invalid AD  : {stats['missing_or_invalid_ad_het']}")
    print(f"Original non-heterozygotes left intact : {stats['original_nonheterozygotes_unchanged']}")
    print(f"Total genotype changes                 : {stats['genotype_changes']}")
    print("=" * 60)
    print(f"Output written to: {output_vcf}")


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Reclassify originally heterozygous VCF genotypes using a "
            "two-sided exact binomial test (H0: alternate allele balance = 0.5). "
            "Original homozygous and missing genotypes are left unchanged."
        )
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Input VCF (.vcf or .vcf.gz)")
    parser.add_argument("-o", "--output", required=True,
                        help="Output VCF (.vcf or .vcf.gz)")
    parser.add_argument("--alpha", type=float, default=0.05,
                        help="Significance level (default: 0.05)")
    parser.add_argument("--min-depth", type=int, default=10,
                        help="Minimum REF+ALT AD depth (default: 10)")
    args = parser.parse_args()

    if not 0 < args.alpha < 1:
        parser.error("--alpha must be between 0 and 1")
    if args.min_depth < 0:
        parser.error("--min-depth must be >= 0")

    try:
        regenotype_vcf(
            input_vcf=args.input,
            output_vcf=args.output,
            alpha=args.alpha,
            min_depth=args.min_depth
        )
    except (OSError, EOFError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
