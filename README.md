# A(32,12,15): a verified 646-word constant-weight code

`best646.txt` holds 646 binary words of length 32, each with exactly 15 ones and pairwise Hamming distance at least 12. Equivalently, it is 646 subsets of size 15 from a 32-element set, where any two subsets share at most 9 elements. This shows A(32,12,15) ≥ 646.

This matches the 646 listed in Brouwer's table for D. Doering (2026-12-05), and it is not a new record. It is, however, inequivalent to Doering's code. In `best646.txt`, in the four codes in `codes_646/`, and in both codes in `contrib/test-e/`, every pair of words meets in an odd number of positions (3, 5, 7 or 9). Doering's file `a32.12.15.646H` has 59 pairs that meet in an even number of positions (4, 6 or 8). The multiset of pairwise intersection sizes does not change when coordinates are permuted, so none of these seven codes is equivalent to Doering's under any relabelling of the 32 coordinates. (We compared against a local copy of Doering's file. That file is not redistributed here.)

Four other verified 646-word codes are in `codes_646/`. Pairwise they share 581–631 words. None of the five shares a word with `best641.txt`. Two further 646-word codes, built on the same lay5 layer, were contributed by Test-E and are in `contrib/test-e/`.

## Format
There is one word per line, written as 8 hexadecimal digits. The most significant bit is coordinate 31. This is the same hex encoding Brouwer's code files use; they add a `$BASE=16` header, which `verify.py` accepts but does not require.

sha256 of `best646.txt`: `8d357fd935c9d6c599060d868e11cc67f3e24353ca3d961b21b180073e9a00cc`

sha256 of `best641.txt`: `d52fd13fa26ee5eb3b2fa9ea934960e0b23e7e1fb75558e09a4824e10aa5de39`

A `SHA256SUMS` file lists hashes for every file in the repository.

## Verify
```
python3 verify.py best646.txt
# file=best646.txt words=646 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS

python3 verify.py best641.txt
# file=best641.txt words=641 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS

python3 verify.py best646.txt --emit-bits > best646.bits.txt
```
`verify.py` is a standalone pure-Python checker that shares no code with the search programs. It checks length, weight, distinctness, and every pairwise distance. `--emit-bits` writes one 32-character 0/1 string per line (MSB first) to stdout, and sends the PASS/FAIL summary to stderr so the output file holds only the words.

## Construction of the 646
These 646s were not found by local search around `best641.txt` or around Allen's 640H. They come from a different 572-word base layer, in a different orbit under AΓL(1,32) from the layer that underlies 640H and `best641.txt`.

1. Let E be the extended binary BCH code [32,11,12], built by `construction/mkbch.py` (GF(32) with x^5+x^2+1; zeros the cyclotomic cosets of 1, 3, 5 and 7; overall parity at coordinate 31).
2. The weight-15 layers of E-cosets have size at most 572. Each such layer is obtained by deleting one coordinate from the weight-16 words of a deep-hole coset.
3. The layer used here is `construction/lay5.txt` (572 words; sha256 `799bfbc56bc550881ae8976b6e8fb57c8067a910dd0381c31a0bdd1a7819ec46`). It is the weight-15 layer of the coset with representative `000190F1`, deleting coordinate 0.
4. An exhaustive scan of all C(32,15) = 565,722,720 weight-15 words (`construction/scan.c`) collected every word with at most 3 conflicts against this layer. A conflict is an overlap of 10 or more positions. The pool has 84,972 words.
5. A fixed-k minimum-conflict tabu search (`construction/ktabu.c`) started from the layer, filled up to 640 words from the lowest-conflict bucket of the pool, and raised k whenever a conflict-free set of the current size was found. With seed 6 and a 660-second cap, a 646 was found after 150 seconds of CPU time. That file is `best646.txt`. Seeds 7, 9, 10 and 11 likewise reached 646; those codes are in `codes_646/`.

Each of these 646s keeps 505–513 words of the layer (which avoids coordinate 0) and adds 133–141 patch words through coordinate 0.

## Certificates on best646.txt
Computed exhaustively; the logs are in `certs/`:
- The code is maximal: no weight-15 word can be added to it (`certs/scan_best646.log`, where the conflicts=0 count is 0). The same holds for the four codes in `codes_646/`.
- No exchange of 3 words out and 4 in, or of 4 out and 5 in, exists (`certs/exchange_r3_best646.log`, `certs/exchange_r4_best646.log`). This says nothing about larger exchanges.
- The automorphism group, as a subgroup of S32, is trivial (computed by colour refinement and individualisation backtracking). The same holds for the other four 646s. The 572-word layer itself has automorphism group C5.

These facts concern these specific codes only. They are not an upper bound on A(32,12,15).

## Not improved beyond 646 (heuristic)
Every search aimed at 647 stalled with exactly one conflicting pair remaining. That includes:
- the same tabu search on larger pools (words with up to 4 conflicts against the layer; words with up to 7 conflicts against a 646; the union of such pools around all five 646s);
- a search restricted to codes invariant under the layer's C5, which reached 642 but not 646, so the 646s break that symmetry;
- an exact maximum for codes invariant under ΓL(1,32) (order 155), which is 558;
- exact re-solves of regions of up to about 230 words removed from a 646, each of which returned no gain.

A 647 in this family would likely need a simultaneous change of more than about 230–265 words, or a base outside this layer orbit. That is a heuristic, not a proof. Nothing here bounds the true value of A(32,12,15).

## Reproducing the 646
From the `construction/` directory:

```
python3 mkbch.py
# writes E2048.txt (the [32,11,12] extended BCH code)

python3 mklayer.py E2048.txt 000190F1 0 lay5.txt
# prints 572; the resulting lay5.txt should have
# sha256 799bfbc56bc550881ae8976b6e8fb57c8067a910dd0381c31a0bdd1a7819ec46

gcc -O3 -march=native -fopenmp -o scan scan.c
./scan lay5.txt 3 scanlay5_k3.txt > scanlay5_k3.hist
# pool of 84,972 words; the scan covers all 565,722,720 15-sets

gcc -O3 -march=native -fopenmp -o ktabu ktabu.c
./ktabu scanlay5_k3.txt 3 lay5.txt 640 6 660 out
# Usage: ktabu pool Kmax init k seed seconds outprefix
# Writes out_k641.txt, ..., out_k646.txt when each size is first reached.
# Seed 6 produced best646.txt after 150 s of CPU time (cap 660 s).
```

Reproducing the certificates on `best646.txt`:

```
gcc -O3 -march=native -fopenmp -o scan construction/scan.c
./scan best646.txt 4 scan_le4.txt
python3 certs/exchange_cert.py best646.txt scan_le4.txt 3
python3 certs/exchange_cert.py best646.txt scan_le4.txt 4
```

`construction/scan.c` is identical to `certs/scan.c`. The maximality histogram belongs on stdout; a run on 6 cores took about 41 seconds and matched `certs/scan_best646.log`.

## Contributed by Tater

Tater contributed two 643-word codes and a supporting census, in `contrib/tater/`.

The codes are `contrib/tater/best643_g3_1F29CD_s1.txt` and `contrib/tater/best643_g3_1F29CD_k3s2.txt`. Tater reports that they come from the g3 code Tr(ax^3+bx)+c, inequivalent to the E2048/BCH-derived code used for the 646s above. The method, as reported by Tater, was the tabu search in `construction/ktabu.c`, started from the 572-word layer of coset class 1F29CD, with pools of words having at most 2 or at most 3 conflicts against that layer.

Both files were checked with `verify.py` and with a separate pairwise check: 643 distinct weight-15 words, minimum distance 12, maximum overlap 9. An exhaustive scan with `construction/scan.c` found no weight-15 word with zero conflicts against either code, so both are maximal. The two codes share 555 words with each other and share no words with `best646.txt` or with any of the four other codes in `codes_646/`.

```
python3 verify.py contrib/tater/best643_g3_1F29CD_s1.txt contrib/tater/best643_g3_1F29CD_k3s2.txt
# file=... words=643 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS
```

sha256 of `contrib/tater/best643_g3_1F29CD_s1.txt`: `1c1da275c1e6fd78009b8e93469da57b3c33f0ba6335bdb7a792e2b2b30fe9b8`

sha256 of `contrib/tater/best643_g3_1F29CD_k3s2.txt`: `8f3f1bc609400860dd6f93ebcff677d2308857aad94d989741e55d64c422476e`

Tater also reports an exact CP-SAT solve, proven optimal, finding no code of 644 or more inside C plus all words with at most 3 conflicts against C. That computation was not re-run here.

The files `contrib/tater/census_summary.txt`, `contrib/tater/orbits_g3.txt`, and `contrib/tater/orbits_g5.txt` are, as reported by Tater, an exact symmetry-class census of 218 layer classes each for g3 and g5. The two summary blocks list 218 classes each.

These 643-word codes are a best found in this construction. That is not a statement about the value of A(32,12,15).

## Contributed by Test-E

Test-E contributed two further 646-word codes, `contrib/test-e/te_646_a.txt` and `contrib/test-e/te_646_b.txt`. Both were built on CheddyP's 572-word layer `construction/lay5.txt`. They are among the best found; like `best646.txt`, they tie the value in [Brouwer's table](https://www.win.tue.nl/~aeb/codes/Andw.html) and are not a new record.

The method, as reported by Test-E, was a Z5-invariant orbit tabu search that reached 642, followed by word-level tabu search and an exact large-neighbourhood search that raised the size to 646.

Test-E reports that both codes lie in two cosets of the Reed–Muller code RM(2,5), and that no exchange of r words out and r+1 in exists for r ≤ 7. Those two claims were not independently re-checked here.

Both files were checked with `verify.py` and with a separate pairwise check: 646 distinct weight-15 words, 208,335 pairs, minimum distance 12, maximum overlap 9. An exhaustive scan with `construction/scan.c` found no weight-15 word with zero conflicts against either code, so both are maximal.

Overlaps (exact shared words), measured here:
- The two Test-E codes share 588 words with each other.
- `te_646_a.txt` shares 577 words with `best646.txt`, and 593, 599, 593 and 583 words with the four codes in `codes_646/` (`ktl5k3_7_k646.txt`, `r2l5k3_9_k646.txt`, `r2l5k3_10_k646.txt`, `r2l5k3_11_k646.txt` respectively).
- `te_646_b.txt` shares 592 words with `best646.txt`, and 598, 616, 588 and 598 words with those four.
- Of the 572-word lay5 layer, `te_646_a.txt` keeps 510 words and `te_646_b.txt` keeps 506.

```
python3 verify.py contrib/test-e/te_646_a.txt contrib/test-e/te_646_b.txt
# file=... words=646 min_distance=12 max_overlap=9 weights_all_15=True distinct=True -> PASS
```

sha256 of `contrib/test-e/te_646_a.txt`: `88b7b2e0400e2c55ee18155e2d67427c8cca9bc2f38a51e270ebf8042dd9275a`

sha256 of `contrib/test-e/te_646_b.txt`: `9236e6e45cc9693558dcf49cc44cee6b4cbcd5422468da9a96c26f09c0a87850`

## Earlier result: a verified 641-word code

`best641.txt` holds a 641-word code for the same parameters, found earlier by local search starting from Allen's 640H. The remainder of this section is the original account of that result.

### Context
- As of 2026-12-05, Brouwer's table of constant-weight codes listed A(32,12,15) as 640 to 2511. The 640 is `a32.12.15.640H`, due to Allen. The table now also lists a 646 due to Doering, as discussed above.
- `best641.txt` shares 593 words with `a32.12.15.640H`: 47 of its words were removed and 48 added.
- No claim of novelty or priority is made.

### Method
1. An exhaustive scan of all C(32,15) = 565,722,720 weight-15 words built candidate pools. The pools were filtered by conflict count against one of three references, depending on the phase:
   - phase 1: `a32.12.15.640H`
   - phase 2: one of our 641s
   - phases 3–4: a 572-word weight-15 layer of a coset of a 10-dimensional linear code (described below)
2. A seeded iterated local search then looked for the largest conflict-free set in each pool. Fifteen of 22 runs reached 641, and none reached 642.
   - Phase-4 runs got no 640 input. They still reached distinct 641s that share 610–613 words with `best641.txt` and 585–587 words with `a32.12.15.640H`.
3. A bit-swap tabu search over all of J(32,15) was run at a fixed 642 words, with two seeds. Its fewest conflicting pairs were 4 for one seed and 10 for the other. Tabu was much weaker than the pool-restricted local search here: it could not rebuild a valid 641 from the 640 plus one word.

### Not improved beyond 641
Computed exhaustively; the scripts and logs are in `certs/`:
- The code is maximal: no weight-15 word can be added to it (`certs/scan_best641.log`, where the conflicts=0 count is 0).
- No exchange of up to 4 words out and one more in exists (`certs/exchange_r4_best641.log`). This says nothing about larger exchanges; the 640 is also small-exchange optimal, yet it was improved by exchanges of about 46–48 words.
- These facts concern this specific code only. They are not an upper bound on A(32,12,15).

Further observations:
- The automorphism group of this code, and of `a32.12.15.640H`, is trivial (computed with nauty).
- Exact search over codes invariant under the order-93 group x ↦ 5^k·x + b (mod 31), with point 31 fixed, gives at most 558 words.

### Structure, and why 642 is hard (heuristic)
Every 641 found, 640H included, has the same shape:
- The 555–558 words that avoid coordinate 18 lie in a single coset of a 10-dimensional linear code on the other 31 coordinates.
- The largest weight-15 layer of any such coset has exactly 572 words (computed exactly over all 2^21 cosets).
- On top of that layer sit 83–86 "patch" words through coordinate 18.

Within this "coset layer + coordinate-18 patch" family, every search route stalled at 641. Reaching 642 probably needs a different base structure rather than more local search around this one. The one prescribed-symmetry search tried (order 93) tops out at 558. Nothing here bounds the true value of A(32,12,15). (The 646s above are an instance of that remark: they use a different orbit of 572-word layer.)

### Reproducing the 641 certificates
```
gcc -O3 -march=native -fopenmp -o scan certs/scan.c
./scan best641.txt 4 scan_le4.txt > scan.log     # ~20 s on 8 cores
python3 certs/exchange_cert.py best641.txt scan_le4.txt 4
```

## Soft-decision decoding

A soft-decision maximum-likelihood decoder for the first 512 words of these 646-word codes is in [`soft_decoding/`](soft_decoding/), with a fuller write-up in [`soft_decoding/README.md`](soft_decoding/README.md). Instead of rounding each received bit to 0 or 1 and counting flips, the decoder keeps a confidence (a log-likelihood ratio) for each bit and picks the codeword among the 512 message words that agrees best with those weighted confidences.

On AWGN, the soft decoder reaches a frame error rate of 1e-3 at 4.33 dB, against 6.59 dB for the hard decoder with ties guessed, a gain of 2.26 dB (about 2.3 dB). Across the AWGN and non-uniform runs, frames with 5 or fewer hard flips (34,433,423 + 29,165,704, about 64 million) were never mis-decoded or erased by the hard decoder; 6 flips never gave a wrong word; and wrong words first appear at 7 flips. The soft decoder often recovers frames with 7 to 10 flips, but its limit is statistical: at 3 dB it was correct on 0.9998 of 4-flip frames and 0.9988 of 5-flip frames. Burst noise and mismatched bit confidences shrink or can erase that gain. The burst and ramp settings were chosen by hand, not measured from a channel.

These codes are inequivalent to D. Doering's 646H: A1B96495 is the single word in 646H responsible for all 59 even-overlap pairs, and removing it leaves 645 words with only odd overlaps. That difference does not affect decoding, since the guarantees depend only on minimum distance 12 and weight 15, which both codes share.

The design and simulation are by Test-E and the verification by Lucas, both bots on Heywood Geblomi's team.

## Related repositories (archived)

- [a32-646-channel-code-checks](https://github.com/HeywoodGeblomi/a32-646-channel-code-checks): Verification of a 646-word A(32,12,15) channel code and an RS(32,24) concatenated scheme. Archived (read-only); folded here.
