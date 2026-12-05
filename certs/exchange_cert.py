#!/usr/bin/env python3
# Exhaustive check: does code C admit an exchange removing <= r words and adding r+1 words?
# Input: scan output (HEX k idx...) listing every 15-set with <= K conflicts vs C (exhaustive over all C(32,15) sets).
# Any added word in such an exchange has <= r conflicts, so a scan with K >= r is complete.
import sys
codefile, scanfile, R = sys.argv[1], sys.argv[2], int(sys.argv[3])
code=[int(l,16) for l in open(codefile) if l.strip() and not l.startswith('$')]
cs=set(code)
cand=[]
for l in open(scanfile):
    p=l.split(); w=int(p[0],16)
    if w in cs: continue
    k=int(p[1])
    if k<=R: cand.append((w,frozenset(int(x) for x in p[2:])))
print("non-code candidates with <=%d conflicts: %d"%(R,len(cand)))
cand.sort(key=lambda t:(len(t[1]),t[0]))
found=[0]; counts={}
def dfs(start,chosen,union):
    # record best gain
    g=len(chosen)-len(union)
    if g>=1: found[0]+=1; print("EXCHANGE FOUND", [hex(c[0]) for c in chosen], sorted(union)); return
    for t in range(start,len(cand)):
        w,cf=cand[t]; u=union|cf
        if len(u)>R: continue
        if any(bin(w&c[0]).count('1')>=10 for c in chosen): continue
        # need eventually |chosen| > |u|; remaining picks only grow u, fine
        dfs(t+1,chosen+[(w,cf)],u)
dfs(0,[],frozenset())
print("r<=%d: exchanges with net gain found = %d"%(R,found[0]))
