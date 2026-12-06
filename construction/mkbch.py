# Extended binary BCH [32,11,12]: cyclic length 31 with zeros alpha^{1,3,5,7} cyclotomic cosets, plus overall parity at coord 31.
import itertools
# GF(32) with x^5+x^2+1
exp=[0]*62; x=1
for i in range(31):
    exp[i]=x; x<<=1
    if x&32: x^=0b100101
for i in range(31,62): exp[i]=exp[i-31]
def cosetof(s): return {(s*2**k)%31 for k in range(5)}
zeros=set()
for s in (1,3,5,7): zeros|=cosetof(s)
# generator poly g(x)=prod (x-alpha^z) over GF(32); coefficients end up binary
log={exp[i]:i for i in range(31)}
def mul(a,b): return 0 if a==0 or b==0 else exp[log[a]+log[b]]
g=[1]
for z in sorted(zeros):
    a=exp[z]; ng=[0]*(len(g)+1)
    for i,c in enumerate(g): ng[i+1]^=c; ng[i]^=mul(c,a)
    g=ng
assert all(c in (0,1) for c in g), g
deg=len(g)-1; k=31-deg
gi=sum(c<<i for i,c in enumerate(g))
rows=[]
for s in range(k):
    v=gi<<s; v|=(bin(v).count('1')&1)<<31; rows.append(v)
words=[]
for m in range(1<<k):
    v=0
    for i in range(k):
        if m>>i&1: v^=rows[i]
    words.append(v)
from collections import Counter
print("k=",k,Counter(bin(w).count('1') for w in words))
open('E2048.txt','w').write(''.join('%08X\n'%w for w in words))
