# A(32,12,15): a verified 641-word constant-weight code

`best641.txt` holds 641 binary words of length 32, each with exactly 15 ones and pairwise Hamming distance at least 12. Equivalently, it is 641 subsets of size 15 from a 32-element set, where any two subsets share at most 9 elements. This shows A(32,12,15) ≥ 641.

## Format
There is one word per line, written as 8 hexadecimal digits. The most significant bit is coordinate 31.
sha256 of `best641.txt`: `d52fd13fa26ee5eb3b2fa9ea934960e0b23e7e1fb75558e09a4824e10aa5de39`

## Verify
```
python3 verify.py best641.txt
# file=best641.txt words=641 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS

python3 verify.py best641.txt --emit-bits > best641.bits.txt
```
`verify.py` is a standalone pure-Python checker. It checks length, weight, distinctness, and every pairwise distance. `--emit-bits` writes one 32-character 0/1 string per line (MSB first) for direct archival with Brouwer's tables.

## Context
- As of 2026-12-05, Brouwer's table of constant-weight codes lists A(32,12,15) as 640 to 2511. The 640 is `a32.12.15.640H`, due to Allen.
- This 641 was found by local search. Unseeded ILS runs also reached 641-word codes that share roughly 583–585 words with this one (differ by 56–58), placing them in the same local basin around the 640 core.
- No claim of novelty or priority is made.

## Method
1. An exhaustive scan of all C(32,15) = 565,722,720 weight-15 words built a pool of candidates that conflict with at most a small threshold against the reference code `a32.12.15.640H` (the archived 640). This is why even unseeded runs stayed inside a ~585-word shared core.
2. A seeded iterated local search then looked for the largest conflict-free set in that pool. Fifteen of 22 runs reached 641, and none reached 642.
3. A bit-swap tabu search fixed at 642 words got no lower than 4 conflicting pairs.

## The 642 barrier
Jumping from a structured seed via a large 46-out/47-in swap into a code with trivial automorphism group, then hitting a 4-conflict floor under bit-swap tabu search, is classic symmetry-breaking saturation. Reaching 642+ typically requires either abandoning that ~585-word core entirely or searching over prescribed automorphism subgroups (orbit/clique formulations) rather than local word perturbations.

## Not improved beyond 641
- The code is maximal: an exhaustive check showed that no weight-15 word can be added to it.
- No exchange of up to 4 words out and one more in exists. This says nothing about larger exchanges, and the 640 was itself improved by a 46-out, 47-in exchange.
- Its automorphism group is trivial.
- These facts concern this specific code only. They are not an upper bound on A(32,12,15).
