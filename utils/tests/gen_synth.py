#!/usr/bin/env python3
# Generate synthetic whole-genome-scale inputs (GTF + TSScall detail file) to
# profile the downstream utils TSSclassify.pl and CLUSTERclassify.py.
# Formats match TSScall: readInReferenceAnnotation (exon/CDS features) and the
# 16-column detail file; obsTSS rows carry Type 'called from reference window'.
import random, sys, os

G = int(sys.argv[1])          # number of transcripts (== obsTSS); uTSS = G too
outdir = sys.argv[2]
random.seed(1)
os.makedirs(outdir, exist_ok=True)
CHROMS = ['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY']
CHRLEN = 240_000_000

# ---- GTF (exon + CDS features, with transcript_id/gene_id/gene_name/type) ----
# also remember each transcript's (chr, strand, tss, ENST, ENSG) for the detail
tx = []
with open(os.path.join(outdir, 'synth.gtf'), 'w') as g:
    for t in range(G):
        chrom = CHROMS[t % len(CHROMS)]      # even spread across chromosomes
        strand = '+' if random.random() < 0.5 else '-'
        gene = t // 2                        # ~2 transcripts per gene
        enst = 'ENST%08d' % t
        ensg = 'ENSG%08d' % gene
        name = 'SYM%07d' % gene
        start = random.randint(1, CHRLEN)
        exons = [(start, start + 200), (start + 500, start + 700),
                 (start + 1000, start + 1500)]
        tr_start, tr_end = start, start + 1500
        tss = tr_start if strand == '+' else tr_end
        attr = ('transcript_id "%s"; gene_id "%s"; gene_name "%s"; '
                'type "protein_coding";' % (enst, ensg, name))
        for (s, e) in exons:
            g.write('\t'.join([chrom, 'synth', 'exon', str(s), str(e), '.',
                               strand, '.', attr]) + '\n')
        g.write('\t'.join([chrom, 'synth', 'CDS', str(start + 100),
                           str(start + 1200), '.', strand, '0', attr]) + '\n')
        tx.append((chrom, strand, tss, enst, ensg))

# ---- detail file (16 columns) --------------------------------------------
HEADER = ['TSS ID', 'Type', 'Transcripts', 'Gene ID', 'Strand', 'Chromosome',
          'Position', 'Reads', 'Divergent?', 'Divergent partner',
          'Divergent distance', 'Convergent?', 'Convergent partner',
          'Convergent distance', 'TSS cluster', 'TSSs in associated cluster']

def row(tid, typ, trs, genes, strand, chrom, pos, reads, cluster, members):
    return '\t'.join([tid, typ, trs, genes, strand, chrom, str(pos), str(reads),
                      'No', 'NA', 'NA', 'No', 'NA', 'NA', cluster, members])

rows = []
cl = 0
# obsTSS: one per transcript, at its TSS
for i, (chrom, strand, tss, enst, ensg) in enumerate(tx):
    # cluster ~20% of them, in small groups of ~3 (shared cluster id)
    cluster, members = 'NA', 'NA'
    if random.random() < 0.20:
        cluster = 'cluster_%d' % (i // 3)
        members = '3'
    rows.append(row('obsTSS_%d' % i, 'called from reference window', enst, ensg,
                    strand, chrom, tss, random.randint(1, 200), cluster, members))
# uTSS: G of them near random genes
for k in range(G):
    chrom, strand, tss, enst, ensg = tx[random.randrange(G)]
    pos = max(1, tss + random.randint(-50000, 50000))
    strand = '+' if random.random() < 0.5 else '-'
    cluster, members = 'NA', 'NA'
    if random.random() < 0.30:
        cluster = 'cluster_%d' % (1_000_000 + k // 3)
        members = '3'
    rows.append(row('uTSS_%d' % k, 'uTSS', 'NA', 'NA', strand, chrom, pos,
                    random.randint(1, 200), cluster, members))

with open(os.path.join(outdir, 'synth.detail.txt'), 'w') as d:
    d.write('\t'.join(HEADER) + '\n')
    for r in rows:
        d.write(r + '\n')

print('G=%d  transcripts=%d  detail_rows=%d' % (G, G, len(rows)))
