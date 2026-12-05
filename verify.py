#!/usr/bin/env python3
"""Independent verifier for constant-weight codes (n=32,w=15,d>=12).
Accepts: Brouwer '$BASE=16' hex files, plain hex lines, or 32-char 0/1 lines.
Pure Python, no shared code with the search programs."""
import sys, itertools
N, W, D = 32, 15, 12
def load(path):
    lines=[l.strip() for l in open(path) if l.strip() and not l.startswith('#')]
    base=None
    if lines and lines[0].startswith('$BASE='):
        base=int(lines[0].split('=')[1]); lines=lines[1:]
    words=[]
    for l in lines:
        if base is None:
            b = 2 if (len(l)==N and set(l)<=set('01')) else 16
        else: b=base
        if b==2:
            if len(l)!=N: raise SystemExit(f"FAIL length {len(l)}: {l}")
            words.append(int(l,2))
        else:
            if len(l)!=8: raise SystemExit(f"FAIL hex length {len(l)}: {l}")
            words.append(int(l,16))
    return words
def main(path):
    ws=load(path); ok=True
    for x in ws:
        if x>>N: print("FAIL word exceeds 32 bits",hex(x)); ok=False
        if bin(x).count('1')!=W: print("FAIL weight",bin(x).count('1'),hex(x)); ok=False
    if len(set(ws))!=len(ws): print("FAIL duplicates", len(ws)-len(set(ws))); ok=False
    mind=N+1; bad=0
    for a,b in itertools.combinations(ws,2):
        d=bin(a^b).count('1')
        if d<mind: mind=d
        if d<D: bad+=1
    if bad: print("FAIL pairs with distance <",D,":",bad); ok=False
    maxov=W-mind//2
    print(f"file={path} words={len(ws)} min_distance={mind} max_overlap={maxov} weights_all_{W}={all(bin(x).count('1')==W for x in ws)} distinct={len(set(ws))==len(ws)} -> {'PASS' if ok else 'FAIL'}")
    return ok
if __name__=='__main__':
    sys.exit(0 if all([main(p) for p in sys.argv[1:]]) else 1)
