#!/usr/bin/env python3
# Synthetic with REALISTIC tight TSS clusters (members within ~150 bp of a seed,
# so a cluster spans <~300 bp, like real TSScall output) plus singleton bulk
# uTSS. Needed for CLUSTERclassify PERFORMANCE: its interval index keys on the
# cluster's start-end span, so clusters must be tight (gen_synth/gen_dense assign
# cluster ids to random-position TSS, giving multi-Mb spans that defeat any index
# -- fine for the correctness gate, wrong for timing).
import random, sys, os
G = int(sys.argv[1])          # number of genes (== obsTSS)
outdir = sys.argv[2]
random.seed(11)
os.makedirs(outdir, exist_ok=True)
CHROMS = ['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY']
CHRLEN = 240_000_000

tx = []
with open(os.path.join(outdir, 'synth.gtf'), 'w') as g:
    for t in range(G):
        chrom = CHROMS[t % len(CHROMS)]
        strand = '+' if random.random() < 0.5 else '-'
        gene = t // 2
        enst = 'ENST%08d' % t; ensg = 'ENSG%08d' % gene; name = 'SYM%07d' % gene
        start = random.randint(1, CHRLEN)
        attr = ('transcript_id "%s"; gene_id "%s"; gene_name "%s"; '
                'type "protein_coding";' % (enst, ensg, name))
        for (s, e) in [(start, start+200), (start+500, start+700), (start+1000, start+1500)]:
            g.write('\t'.join([chrom, 'synth', 'exon', str(s), str(e), '.', strand, '.', attr]) + '\n')
        g.write('\t'.join([chrom, 'synth', 'CDS', str(start+100), str(start+1200), '.', strand, '0', attr]) + '\n')
        tx.append((chrom, strand, start if strand == '+' else start+1500, enst, ensg))

HEADER = ['TSS ID', 'Type', 'Transcripts', 'Gene ID', 'Strand', 'Chromosome',
          'Position', 'Reads', 'Divergent?', 'Divergent partner',
          'Divergent distance', 'Convergent?', 'Convergent partner',
          'Convergent distance', 'TSS cluster', 'TSSs in associated cluster']

def row(tid_, typ, trs, gns, strand, chrom, pos, reads, cl, mem):
    return '\t'.join([tid_, typ, trs, gns, strand, chrom, str(pos), str(reads),
                      'No', 'NA', 'NA', 'No', 'NA', 'NA', cl, mem])

rows = []
uid = 0
clid = 0
for i, (chrom, strand, tss, enst, ensg) in enumerate(tx):
    cl, mem = 'NA', 'NA'
    if random.random() < 0.2:                    # tight cluster seeded at this obsTSS
        cl = 'cluster_%d' % clid; mem = '3'; clid += 1
        for _ in range(2):                       # 2 companion uTSS within +-150 bp
            p = max(1, tss + random.randint(-150, 150))
            st = '+' if random.random() < 0.5 else '-'
            rows.append(row('uTSS_%d' % uid, 'uTSS', 'NA', 'NA', st, chrom, p,
                            random.randint(1, 200), cl, mem)); uid += 1
    rows.append(row('obsTSS_%d' % i, 'called from reference window', enst, ensg,
                    strand, chrom, tss, random.randint(1, 200), cl, mem))
for _ in range(G):                               # singleton bulk uTSS (cluster NA)
    chrom, _s, tss, _e, _g = tx[random.randrange(G)]
    p = max(1, tss + random.randint(-50000, 50000))
    st = '+' if random.random() < 0.5 else '-'
    rows.append(row('uTSS_%d' % uid, 'uTSS', 'NA', 'NA', st, chrom, p,
                    random.randint(1, 200), 'NA', 'NA')); uid += 1

with open(os.path.join(outdir, 'synth.detail.txt'), 'w') as d:
    d.write('\t'.join(HEADER) + '\n')
    for r in rows:
        d.write(r + '\n')
print('genes=%d detail_rows=%d clusters=%d' % (G, len(rows), clid))
