#!/usr/bin/env python3
# Dense synthetic: multi-isoform genes (realistic lengths) + uTSS placed INSIDE
# gene bodies, so TSS overlap multiple transcripts -> exercises the multi-value
# ";"-joined columns (the part that distinguishes canonical byte-identity).
import random, sys, os
G = int(sys.argv[1])          # number of genes
outdir = sys.argv[2]
random.seed(7)
os.makedirs(outdir, exist_ok=True)
CHROMS = ['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY']
CHRLEN = 240_000_000

genes = []      # (chrom, strand, locus_start, locus_len, [transcripts])
tx = []         # (chrom, strand, tss, enst, ensg)
tid = 0
with open(os.path.join(outdir, 'synth.gtf'), 'w') as g:
    for gi in range(G):
        chrom = CHROMS[gi % len(CHROMS)]
        strand = '+' if random.random() < 0.5 else '-'
        locus = random.randint(1, CHRLEN)
        L = random.randint(2000, 50000)
        ngenes_tx = []
        for iso in range(random.randint(1, 4)):          # 1-4 isoforms
            s = locus + random.randint(0, 300)
            e = locus + L - random.randint(0, 300)
            enst = 'ENST%08d' % tid; tid += 1
            ensg = 'ENSG%08d' % gi
            name = 'SYM%07d' % gi
            attr = ('transcript_id "%s"; gene_id "%s"; gene_name "%s"; '
                    'type "protein_coding";' % (enst, ensg, name))
            exons = [(s, s + 200), (s + (e - s)//2, s + (e - s)//2 + 200), (e - 200, e)]
            for (a, b) in exons:
                g.write('\t'.join([chrom, 'synth', 'exon', str(a), str(b), '.',
                                   strand, '.', attr]) + '\n')
            g.write('\t'.join([chrom, 'synth', 'CDS', str(s + 300), str(e - 300),
                               '.', strand, '0', attr]) + '\n')
            tss = s if strand == '+' else e
            tx.append((chrom, strand, tss, enst, ensg))
            ngenes_tx.append((s, e))
        genes.append((chrom, strand, locus, L))

HEADER = ['TSS ID', 'Type', 'Transcripts', 'Gene ID', 'Strand', 'Chromosome',
          'Position', 'Reads', 'Divergent?', 'Divergent partner',
          'Divergent distance', 'Convergent?', 'Convergent partner',
          'Convergent distance', 'TSS cluster', 'TSSs in associated cluster']

def row(tid_, typ, trs, gns, strand, chrom, pos, reads, cl, mem):
    return '\t'.join([tid_, typ, trs, gns, strand, chrom, str(pos), str(reads),
                      'No', 'NA', 'NA', 'No', 'NA', 'NA', cl, mem])

rows = []
for i, (chrom, strand, tss, enst, ensg) in enumerate(tx):
    cl, mem = ('NA', 'NA')
    if random.random() < 0.2:
        cl, mem = 'cluster_%d' % (i // 3), '3'
    rows.append(row('obsTSS_%d' % i, 'called from reference window', enst, ensg,
                    strand, chrom, tss, random.randint(1, 200), cl, mem))
# uTSS: placed inside a random gene body so they overlap that gene's isoforms
for k in range(G):
    chrom, strand0, locus, L = genes[random.randrange(G)]
    pos = locus + random.randint(0, L)
    strand = '+' if random.random() < 0.5 else '-'
    cl, mem = ('NA', 'NA')
    if random.random() < 0.3:
        cl, mem = 'cluster_%d' % (1_000_000 + k // 3), '3'
    rows.append(row('uTSS_%d' % k, 'uTSS', 'NA', 'NA', strand, chrom, pos,
                    random.randint(1, 200), cl, mem))

with open(os.path.join(outdir, 'synth.detail.txt'), 'w') as d:
    d.write('\t'.join(HEADER) + '\n')
    for r in rows:
        d.write(r + '\n')
print('genes=%d transcripts=%d detail_rows=%d' % (G, len(tx), len(rows)))
