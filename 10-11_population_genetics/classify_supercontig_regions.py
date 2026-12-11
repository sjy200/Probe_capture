#!/usr/bin/env python3
"""
classify_supercontig_regions.py
Cross-species exon boundary refinement, CDS validation, 4D site classification.
Includes genomic-locus deduplication via CD-HIT and relaxed cross-species mapping.
Coordinates are output on Species B supercontigs (0-based BED).
"""

import sys, os, subprocess, re as regex, argparse, tempfile
from collections import defaultdict

FOURFOLD = {
    "GCT","GCC","GCA","GCG","GGT","GGC","GGA","GGG","CCT","CCC","CCA","CCG",
    "ACT","ACC","ACA","ACG","GTT","GTC","GTA","GTG","CTT","CTC","CTA","CTG",
    "CGT","CGC","CGA","CGG","TCT","TCC","TCA","TCG"
}
STOPS = {"TAA","TAG","TGA"}
COMP = str.maketrans("ATCGNatcgn", "TAGCNtagcn")

def load_fasta(fname):
    seqs = {}
    with open(fname) as f:
        cur = None
        for l in f:
            if l.startswith(">"): cur = l[1:].split()[0]; seqs[cur] = []
            else: seqs[cur].append(l.strip())
    for k in seqs: seqs[k] = "".join(seqs[k]).upper()
    return seqs

def run_miniprot(target_fa, query_faa, threads=4):
    """
    Run miniprot to align protein sequences to the genome.
    Outputs standard PAF format which includes the 'cg:Z:' tag for CIGAR strings.
    """
    cmd = [
        "miniprot", "-t", str(threads), 
        target_fa, query_faa
    ]
    print(f"[RUN] {' '.join(cmd)}", file=sys.stderr)
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        print(f"[ERROR] miniprot failed:\n{res.stderr}", file=sys.stderr)
        sys.exit(1)
    return res.stdout

def parse_cigar_genomic(cigar, ref_start, ref_end, strand):
    """Yield zero-based, half-open genomic blocks in protein alignment order."""
    if strand not in {"+", "-"} or not 0 <= ref_start < ref_end:
        raise ValueError("Invalid PAF target interval or strand")

    direction = 1 if strand == "+" else -1
    cursor = ref_start if strand == "+" else ref_end
    offset = 0
    for match in regex.finditer(r'([1-9]\d*)([MIDNSHP=XFGUV])', cigar):
        if match.start() != offset:
            raise ValueError(f"Invalid protein CIGAR: {cigar}")
        offset = match.end()
        count, op = int(match.group(1)), match.group(2)
        if op in "M=X":
            spans = (("exon", 3 * count),)
        elif op == "D":
            # Retain the existing exclusion of target deletions from the CDS.
            spans = (("deletion", 3 * count),)
        elif op in "FG":
            spans = (("exon", count),)
        elif op == "N":
            spans = (("intron", count),)
        elif op in "UV":
            # miniprot includes the split codon's three bases in the operation length.
            if count < 4:
                raise ValueError(f"Invalid split-codon intron length in {cigar}")
            phase = 1 if op == "U" else 2
            spans = (("exon", phase), ("intron", count - 3), ("exon", 3 - phase))
        else:
            continue  # Insertions and clipping/padding do not advance the target.

        for kind, length in spans:
            next_cursor = cursor + direction * length
            if not ref_start <= next_cursor <= ref_end:
                raise ValueError(f"Protein CIGAR exceeds the PAF target span: {cigar}")
            if kind != "deletion":
                yield kind, min(cursor, next_cursor), max(cursor, next_cursor)
            cursor = next_cursor

    if offset != len(cigar) or cursor != (ref_end if strand == "+" else ref_start):
        raise ValueError(f"Protein CIGAR does not match the PAF target span: {cigar}")

def run_cdhit_dedup(fasta_path, identity=0.95, threads=4):
    out_prefix = os.path.join(tempfile.gettempdir(), f"cdhit_qual_{os.getpid()}")
    # -d 0 preserves full FASTA headers in .clstr file (critical for ID matching)
    cmd = ["cd-hit-est", "-i", fasta_path, "-o", f"{out_prefix}.fa", 
           "-c", str(identity), "-n", "10", "-T", str(threads), "-d", "0", "-M", "0"]
    print(f"[RUN] {' '.join(cmd)}", file=sys.stderr)
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        print(f"[ERROR] cd-hit-est failed:\n{res.stderr}", file=sys.stderr)
        sys.exit(1)
    return f"{out_prefix}.fa.clstr"

def parse_cdhit_reps(clstr_file):
    reps = set()
    with open(clstr_file) as f:
        for line in f:
            if "*" not in line or ">" not in line:
                continue
            # Extract full ID after '>'
            raw = line.split(">", 1)[1]
            # CD-HIT appends '...', ',', '|', or space. Strip them safely.
            clean = raw.split()[0].split(",")[0].split("|")[0].replace("...", "")
            if clean:
                reps.add(clean)
    return reps

def main():
    parser = argparse.ArgumentParser(description="Cross-species exon/4D site refinement with genomic deduplication")
    # Note: For miniprot, ref_cds should technically be a protein sequence FASTA (.faa)
    parser.add_argument("-r", "--ref_cds", required=True, help="Species A Protein/Transcript FASTA (miniprot query)")
    parser.add_argument("-q", "--supercontigs", required=True, help="Species B supercontigs FASTA (miniprot target)")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    parser.add_argument("-t", "--threads", type=int, default=4, help="Threads for miniprot & cd-hit")
    parser.add_argument("--min_aa", type=int, default=60, help="Min CDS length (aa) before stop/end")
    parser.add_argument("--cdhit_id", type=float, default=0.95, help="CD-HIT identity threshold for deduplication")
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # 1. Load sequences
    print("[LOAD] Loading FASTA files...", file=sys.stderr)
    genome = load_fasta(args.supercontigs)
    transcripts = load_fasta(args.ref_cds)
    print(f"  Supercontigs: {len(genome)}, Query sequences: {len(transcripts)}", file=sys.stderr)

    # 2. Align (Supercontigs = target, Ref = query)
    print("[ALIGN] Mapping reference proteins to supercontigs via miniprot...", file=sys.stderr)
    paf_text = run_miniprot(args.supercontigs, args.ref_cds, args.threads)

    # 3. Parse PAF & validate variants
    print("[VALIDATE] Checking CDS quality & stop codons...", file=sys.stderr)
    qualified = []
    gff_lines = []
    
    for line in paf_text.splitlines():
        if not line or line.startswith("@"): continue
        p = line.strip().split("\t")
        if len(p) < 12: continue  # PAF must have at least 12 columns
        
        qname = p[0]
        strand = p[4]
        rname = p[5]
        ref_start, ref_end = int(p[7]), int(p[8])
        mapq = int(p[11])
        
        # miniprot stores the protein CIGAR in the cg:Z: tag.
        cig = None
        for tag in p[12:]:
            if tag.startswith("cg:Z:"):
                cig = tag[5:]
                break
        
        if not cig: continue # Skip if no detailed CIGAR available
        
        if rname not in genome: continue

        try:
            if ref_end > len(genome[rname]):
                raise ValueError("PAF target end exceeds the FASTA sequence length")
            blocks = list(parse_cigar_genomic(cig, ref_start, ref_end, strand))
        except ValueError as exc:
            parser.error(f"{qname} aligned to {rname}: {exc}")

        gff_lines.append(f"{rname}\tminiprot\tmRNA\t{ref_start + 1}\t{ref_end}\t{mapq}\t{strand}\t.\tID={qname};Target={qname}")

        spliced_seq, coord_map = [], []
        for typ, rs, re in blocks:
            if typ == "exon":
                seq = genome[rname][rs:re]
                if strand == "+":
                    spliced_seq.append(seq)
                    positions = range(rs, re)
                else:
                    spliced_seq.append(seq[::-1].translate(COMP))
                    positions = range(re - 1, rs - 1, -1)
                coord_map.extend((rname, position) for position in positions)
        
        full_seq = "".join(spliced_seq)

        stop_idx = len(full_seq)
        for i in range(0, len(full_seq)-2, 3):
            if full_seq[i:i+3] in STOPS:
                stop_idx = i + 3
                break

        min_bp = args.min_aa * 3
        if stop_idx <= min_bp: continue
        trunc_seq = full_seq[:stop_idx]
        trunc_coords = coord_map[:stop_idx]
        if len(trunc_seq) < min_bp: continue

        intron_coords = set()
        for typ, rs, re in blocks:
            if typ == "intron":
                intron_coords.update((rname, p) for p in range(rs, re))

        qualified.append({
            "id": qname,
            "rname": rname,
            "strand": strand,
            "seq": trunc_seq,
            "coords": trunc_coords,
            "introns": intron_coords
        })

    with open(os.path.join(args.outdir, "alignments.gff3"), "w") as f:
        f.write("\n".join(gff_lines) + "\n")

    print(f"  Initial qualified variants: {len(qualified)}", file=sys.stderr)

    # 4. CD-HIT Deduplication on Qualified CDS
    print("[CD-HIT] Deduplicating qualified loci...", file=sys.stderr)
    tmp_qual_fa = os.path.join(args.outdir, "tmp_qualified.fasta")
    with open(tmp_qual_fa, "w") as f:
        for v in qualified:
            f.write(f">{v['id']}\n{v['seq']}\n")

    clstr_file = run_cdhit_dedup(tmp_qual_fa, args.cdhit_id, args.threads)
    rep_ids = parse_cdhit_reps(clstr_file)
    
    print(f"  CD-HIT found {len(rep_ids)} cluster representatives.", file=sys.stderr)
    
    if not rep_ids:
        print("  [WARN] CD-HIT parser returned 0 IDs. Falling back to keeping all qualified variants.", file=sys.stderr)
        kept_variants = qualified
    else:
        kept_variants = [v for v in qualified if v["id"] in rep_ids]
        print(f"  Retained after CD-HIT ({args.cdhit_id*100:.0f}% identity): {len(kept_variants)} loci", file=sys.stderr)

    # 5. Build site sets from retained variants
    all_exons, all_introns = set(), set()
    all_4d, all_non4d = set(), set()
    multi_iso_supercontigs = defaultdict(set)

    for v in kept_variants:
        multi_iso_supercontigs[v["rname"]].add(v["id"])
        all_introns.update(v["introns"])
        
        for idx, (chr, gpos) in enumerate(v["coords"]):
            all_exons.add((chr, gpos))
            if idx % 3 in (0, 1) or idx + 2 >= len(v["seq"]):
                all_non4d.add((chr, gpos))
            else:
                codon = v["seq"][idx-2:idx+1]
                if codon in FOURFOLD:
                    all_4d.add((chr, gpos))
                else:
                    all_non4d.add((chr, gpos))

    # Export final qualified CDS
    with open(os.path.join(args.outdir, "qualified_cds.fasta"), "w") as f:
        for v in kept_variants:
            f.write(f">{v['id']}\n{v['seq']}\n")

    # 6. Apply Priority Rules
    final_exons = all_exons
    final_introns = all_introns - all_exons  # exon > intron
    final_non4d = all_non4d
    final_4d = all_4d - all_non4d  # non-4D > 4D

    def set_to_bed(site_set):
        if not site_set: return ""
        sorted_sites = sorted(site_set, key=lambda x: (x[0], x[1]))
        bed = []
        cur_chr, cur_s = sorted_sites[0]
        cur_e = cur_s + 1
        for ch, p in sorted_sites[1:]:
            if ch == cur_chr and p == cur_e: cur_e += 1
            else:
                bed.append(f"{cur_chr}\t{cur_s}\t{cur_e}")
                cur_chr, cur_s, cur_e = ch, p, p + 1
        bed.append(f"{cur_chr}\t{cur_s}\t{cur_e}")
        return "\n".join(bed) + "\n"

    for fname, sites in {"exon.bed": final_exons, "intron.bed": final_introns,
                         "4d.bed": final_4d, "non4d.bed": final_non4d}.items():
        with open(os.path.join(args.outdir, fname), "w") as f:
            f.write(set_to_bed(sites))

    # 7. Statistics
    alt_splice_count = sum(1 for sc, qs in multi_iso_supercontigs.items() if len(qs) > 1)
    print("\n=== PIPELINE STATISTICS ===", file=sys.stderr)
    print(f"Qualified variants before dedup: {len(qualified)}", file=sys.stderr)
    print(f"Loci retained after CD-HIT: {len(kept_variants)}", file=sys.stderr)
    print(f"Supercontigs with ≥2 alternative splice variants: {alt_splice_count}", file=sys.stderr)
    print(f"Final exon sites: {len(final_exons):,} bp", file=sys.stderr)
    print(f"Final intron sites: {len(final_introns):,} bp", file=sys.stderr)
    print(f"Final 4D sites: {len(final_4d):,} bp ({len(final_4d)/max(len(final_exons),1)*100:.1f}% of exon)", file=sys.stderr)
    print(f"Final non-4D sites: {len(final_non4d):,} bp", file=sys.stderr)
    print(f"Priority check: 4D + non4D = {len(final_4d)+len(final_non4d):,} bp (matches exon)", file=sys.stderr)
    print(f"Outputs: {args.outdir}/", file=sys.stderr)

    # Cleanup temp files
    for f in [tmp_qual_fa, clstr_file, clstr_file.replace(".clstr", ".fa")]:
        if os.path.exists(f): os.remove(f)

if __name__ == "__main__":
    main()
