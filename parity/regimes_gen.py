#!/usr/bin/env python3
"""Synthetic text and reads isolating one regime of the search (see regimes.sh).
usage: regimes_gen.py <out prefix> <copies> <divergence %> [unique Mbp]
Text: unique random sequence, families of 1 kb repeats (8 Mbp in all; <copies> copies each, differing from the
family's consensus at <divergence> % of the bases, on random strands), and one family of 2,000 exact copies that no
read is from: without any frequent k-mer the C++ program crashes when it builds an index of shapes.
Reads of 100 bases: <prefix>.hit.fq from the consensus sequences, .err.fq the same with 10 % substitutions (few
k-mers found, many minimisers), .miss.fq random."""
import sys, numpy as np
out, copies, div = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])/100
uniq = int(float(sys.argv[4])*1e6) if len(sys.argv) > 4 else 4_000_000
rng = np.random.default_rng(copies*1000+int(div*1000)); B = np.frombuffer(b"ACGT", dtype=np.uint8); L = 1000
nf = max(1, 8_000_000//(copies*L)); cons = rng.integers(0, 4, (nf, L), dtype=np.uint8)
def family(f, name, cons, copies, div):
    for c0 in range(0, copies, 64):
        c = min(64, copies-c0); x = np.repeat(cons, c, axis=0)
        m = rng.random(x.shape) < div; x[m] = (x[m]+rng.integers(1, 4, int(m.sum()), dtype=np.uint8)) % 4
        r = rng.random(len(x)) < .5; x[r] = 3-x[r][:, ::-1]
        sp = B[rng.integers(0, 4, (len(x), 60))]
        f.write(b">%s%d\n" % (name, c0)+np.concatenate([B[x], sp], axis=1).tobytes()+b"\n")
u = rng.integers(0, 4, uniq, dtype=np.uint8)
with open(out+".fa", "wb") as f:
    for s in range(0, uniq, 50_000_000):
        f.write(b">u%d\n" % s+B[u[s:s+50_000_000]].tobytes()+b"\n")
    family(f, b"r", cons, copies, div)
    family(f, b"x", rng.integers(0, 4, (1, L), dtype=np.uint8), 2000, 0)
def reads(name, q):
    with open(out+"."+name+".fq", "wb") as f:
        for r in B[q]: f.write(b"@r\n"+r.tobytes()+b"\n+\n"+b"I"*100+b"\n")
def sample(n):
    if copies == 1:  # single-copy: from the unique sequence, all over the index
        q = u[rng.integers(0, uniq-100, n)[:, None]+np.arange(100)]
    else:
        q = cons[rng.integers(0, nf, n)[:, None], rng.integers(0, L-100, n)[:, None]+np.arange(100)]
    r = rng.random(n) < .5; q[r] = 3-q[r][:, ::-1]
    return q
reads("hit", sample(20000 if copies > 8 else 100000))
q = sample(100000); m = rng.random(q.shape) < .1; q[m] = (q[m]+rng.integers(1, 4, int(m.sum()), dtype=np.uint8)) % 4
reads("err", q)
reads("miss", rng.integers(0, 4, (100000, 100), dtype=np.uint8))
