#!/usr/bin/env python3
"""Soft-decision ML decoder vs hard nearest-neighbour decoder for the A(32,12,15) 646-word code.
Uses the first 512 words (9-bit messages), as in the 9-bit message encoder for the concatenated construction.
BPSK: bit 0 -> +1, bit 1 -> -1.  Soft ML = argmax of correlation sum_i x_i(c) L_i.
Hard decoder = same correlation on sign(L) (= min Hamming distance); exact tie -> erasure.
Run:  python3 soft.py [quick]
The inner code is contrib/test-e/te_646_a.txt in this repository (or te_646_a.txt next to this script).
"""
import sys, json, time, math
from pathlib import Path
import numpy as np
from math import erfc, sqrt, log10

QUICK = len(sys.argv) > 1 and sys.argv[1] == 'quick'
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = str(HERE)
_CODE = HERE / 'te_646_a.txt'
if not _CODE.is_file():
    _CODE = ROOT / 'contrib' / 'test-e' / 'te_646_a.txt'
W = [int(l.split()[0], 16) for l in open(_CODE) if l.strip()]
assert len(W) == 646
C = W[:512]
bits = np.array([[(w >> i) & 1 for i in range(32)] for w in C], dtype=np.int8)   # 512x32
S = (1 - 2 * bits).astype(np.float32)                                            # 512x32 +-1
assert (bits.sum(1) == 15).all()
R = 9 / 32
Q = lambda x: 0.5 * erfc(x / sqrt(2))
CH = 20000

def sigma2_awgn(ebn0_db):
    # BPSK, Es=1 per coded bit, Eb = Es/R, N0 = Eb/(Eb/N0), sigma^2 = N0/2 = 1/(2 R Eb/N0)
    return 1.0 / (2 * R * 10 ** (ebn0_db / 10))

# ---------------- decoders ----------------
def hard_decode(h):
    """h: (N,32) +-1 hard decisions. returns idx, ties (number of codewords at min distance)"""
    M = h @ S.T                        # = 32 - 2*dist, exact in float32
    mx = M.max(1)
    ties = (M == mx[:, None]).sum(1)
    return M.argmax(1), ties

def soft_decode(L):
    M = L.astype(np.float32) @ S.T
    idx = M.argmax(1)
    P = np.partition(M, -2, axis=1)
    return idx, P[:, -1] - P[:, -2]    # best index, top-two metric gap

# ---------------- channels: return X, hard h, dict of LLR sets ----------------
def tx(rng, N):
    m = rng.integers(0, 512, N)
    return m, S[m]

def ch_awgn(rng, N, ebn0):
    m, X = tx(rng, N); s2 = sigma2_awgn(ebn0)
    y = X + math.sqrt(s2) * rng.standard_normal((N, 32)).astype(np.float32)
    return m, X, np.where(y >= 0, 1, -1).astype(np.float32), {'soft': 2 * y / s2}

def ch_persig(rng, N, s2vec):
    m, X = tx(rng, N); s2vec = np.asarray(s2vec, np.float32)
    y = X + np.sqrt(s2vec) * rng.standard_normal((N, 32)).astype(np.float32)
    return m, X, np.where(y >= 0, 1, -1).astype(np.float32), {'soft': 2 * y / s2vec, 'soft_mismatch': y}

def ramp_s2(ebn0, ratio_sigma=4.0):
    v = np.linspace(1, ratio_sigma ** 2, 32); return v / v.mean() * sigma2_awgn(ebn0)   # mean variance matched

HOT = [3, 11, 19, 27]
def hot_s2(ebn0, ratio_var=16.0):
    v = np.ones(32); v[HOT] = ratio_var; return v / v.mean() * sigma2_awgn(ebn0)

def ge_params(ebn0, L, pib=0.2, rho=16.0, iid=False):
    """Gilbert-Elliott: mean noise variance matched to AWGN at ebn0; sigma_b^2/sigma_g^2 = rho; P(bad)=pib; mean bad run L."""
    sg2 = sigma2_awgn(ebn0) / ((1 - pib) + pib * rho); sb2 = rho * sg2
    if iid: pbg, pgb = 1 - pib, pib
    else: pbg = 1.0 / L; pgb = pbg * pib / (1 - pib)
    return sg2, sb2, pgb, pbg

def ge_raw_ber(sg2, sb2, pib): return (1 - pib) * Q(1 / sqrt(sg2)) + pib * Q(1 / sqrt(sb2))

def ch_ge(rng, N, sg2, sb2, pgb, pbg):
    m, X = tx(rng, N)
    pib = pgb / (pgb + pbg)
    st = rng.random(N) < pib
    s2 = np.empty((N, 32), np.float32)
    for i in range(32):
        s2[:, i] = np.where(st, sb2, sg2)
        u = rng.random(N)
        st = np.where(st, u >= pbg, u < pgb)
    y = X + np.sqrt(s2) * rng.standard_normal((N, 32)).astype(np.float32)
    return m, X, np.where(y >= 0, 1, -1).astype(np.float32), {'soft': 2 * y / s2, 'soft_mismatch': y}

def bsc_ramp_p(scale, p0=0.01, ratio=20.0):
    p = np.linspace(p0, p0 * ratio, 32) * scale; return np.clip(p, 1e-4, 0.45)

def ch_bsc(rng, N, p):
    m, X = tx(rng, N)
    fl = rng.random((N, 32)) < p
    h = np.where(fl, -X, X)
    Lm = np.log((1 - p) / p).astype(np.float32)
    return m, X, h, {'soft': h * Lm}

# ---------------- accumulation ----------------
THR = (2.0, 4.0, 8.0)
class Acc:
    def __init__(self):
        self.N = 0; self.h_ok = 0; self.h_era = 0; self.h_wrong = 0; self.h_guess_err = 0.0
        self.s = {}   # per soft variant: dict(err=..., era_T=..., wrong_T=...)
        self.hist = {}  # flips -> [n, hard ok, hard era, hard wrong, {variant: soft ok}]
        self.viol = {'le5_bad': 0, 'six_wrong': 0, 'n_le5': 0, 'n_six': 0, 'n_seven': 0, 'seven_wrong': 0}
    def add(self, m, X, h, Ls):
        N = len(m); self.N += N
        hi, ties = hard_decode(h)
        flips = (h != X).sum(1)
        ok = (ties == 1) & (hi == m); era = ties > 1; wr = (ties == 1) & (hi != m)
        # tie-guess error prob: true word in tie set?  (recompute membership)
        if era.any():
            Mt = (h[era] @ S.T); mx = Mt.max(1)
            intie = (Mt[np.arange(era.sum()), m[era]] == mx)
            guess = np.where(intie, 1 - 1.0 / ties[era], 1.0).sum()
        else: guess = 0.0
        self.h_ok += ok.sum(); self.h_era += era.sum(); self.h_wrong += wr.sum()
        self.h_guess_err += wr.sum() + guess
        v = self.viol
        v['n_le5'] += (flips <= 5).sum(); v['le5_bad'] += ((flips <= 5) & ~ok).sum()
        v['n_six'] += (flips == 6).sum(); v['six_wrong'] += ((flips == 6) & wr).sum()
        v['n_seven'] += (flips == 7).sum(); v['seven_wrong'] += ((flips == 7) & wr).sum()
        sres = {}
        for name, L in Ls.items():
            si, gap = soft_decode(L); sok = si == m; sres[name] = sok
            a = self.s.setdefault(name, {'err': 0, **{f'era{T}': 0 for T in THR}, **{f'wrong{T}': 0 for T in THR}})
            a['err'] += (~sok).sum()
            for T in THR:
                a[f'era{T}'] += (gap < T).sum(); a[f'wrong{T}'] += ((~sok) & (gap >= T)).sum()
        # histogram by hard flip count
        for k in np.unique(flips):
            sel = flips == k
            e = self.hist.setdefault(int(k), {'n': 0, 'hok': 0, 'hera': 0, 'hwr': 0, 'sok': {}})
            e['n'] += int(sel.sum()); e['hok'] += int(ok[sel].sum()); e['hera'] += int(era[sel].sum()); e['hwr'] += int(wr[sel].sum())
            for name, sok in sres.items():
                e['sok'][name] = e['sok'].get(name, 0) + int(sok[sel].sum())
                e.setdefault('sok_hf', {})[name] = e.get('sok_hf', {}).get(name, 0) + int((sok & ~ok)[sel].sum())
    # rates
    def fer_hard_fail(self): return (self.h_era + self.h_wrong) / self.N      # erasure counted as failure
    def fer_hard_guess(self): return self.h_guess_err / self.N
    def fer_hard_undet(self): return self.h_wrong / self.N
    def fer_hard_era(self): return self.h_era / self.N
    def fer_soft(self, name='soft'): return self.s[name]['err'] / self.N

def merge_hist(dst, src):
    for k, e in src.items():
        d = dst.setdefault(k, {'n': 0, 'hok': 0, 'hera': 0, 'hwr': 0, 'sok': {}})
        for f in ('n', 'hok', 'hera', 'hwr'): d[f] += e[f]
        for nm, c in e['sok'].items(): d['sok'][nm] = d['sok'].get(nm, 0) + c
        for nm, c in e.get('sok_hf', {}).items(): d.setdefault('sok_hf', {})[nm] = d.setdefault('sok_hf', {}).get(nm, 0) + c

def run(chfun, rng, Nmax, stop_err=300, *args, **kw):
    a = Acc()
    while a.N < Nmax:
        a.add(*chfun(rng, CH, *args, **kw))
        if a.s['soft']['err'] >= stop_err and a.h_wrong + a.h_era >= stop_err: break
    return a

def fmt(x, N):
    return f'{x:.2e}' if x > 0 else f'<{3.0 / N:.0e}'

if __name__ == '__main__':
    t0 = time.time()
    rep = {}
    NMAX = 2_000_000 if not QUICK else 100_000
    # ---------- sanity: no noise ----------
    m = np.arange(512); X = S.copy()
    hi, ties = hard_decode(X); si, gap = soft_decode(X * 5.0)
    assert (hi == m).all() and (ties == 1).all() and (si == m).all()
    print('SANITY: noiseless -> hard and soft correct for all 512 words')
    # ---------- hard 5/6/7 deterministic & random check ----------
    rng = np.random.default_rng(1)
    chk = {}
    for k in range(0, 11):
        n = 512 * (40 if not QUICK else 4); mm = np.repeat(np.arange(512), n // 512)
        Xk = S[mm].copy(); hk = Xk.copy()
        for j in range(len(mm)):
            hk[j, rng.choice(32, k, replace=False)] *= -1
        hi, ties = hard_decode(hk)
        chk[k] = dict(n=len(mm), ok=int(((ties == 1) & (hi == mm)).sum()), era=int((ties > 1).sum()), wrong=int(((ties == 1) & (hi != mm)).sum()))
    print('random-flip hard check', chk)
    # adversarial: flip j of the 12 differing bits toward a neighbour at distance 12
    adv = {}
    pc = lambda x: bin(x).count('1')
    pairs = [(i, j) for i in range(0, 512, 7) for j in range(512) if j != i and pc(C[i] ^ C[j]) == 12][:3000]
    for j in (5, 6, 7):
        res = {'ok': 0, 'era': 0, 'wrong': 0}
        for (a_, b_) in pairs:
            d = [t for t in range(32) if ((C[a_] ^ C[b_]) >> t) & 1]
            h = S[a_].copy()
            for t in d[:j]: h[t] *= -1
            hi, ties = hard_decode(h[None])
            r = 'era' if ties[0] > 1 else ('ok' if hi[0] == a_ else 'wrong'); res[r] += 1
        adv[j] = res
    print('adversarial flips toward d=12 neighbour', adv, 'pairs', len(pairs))
    rep['hard_check_random'] = chk; rep['hard_check_adv'] = adv
    # ---------- (a) AWGN sweep ----------
    grid = np.arange(0, 9.01, 0.25) if not QUICK else np.arange(0, 9.01, 1.0)
    rngA = np.random.default_rng(20261206)
    awgn = {}; pooled_hist = {}; viol_tot = {'le5_bad': 0, 'six_wrong': 0, 'n_le5': 0, 'n_six': 0, 'n_seven': 0, 'seven_wrong': 0}
    print('AWGN: sigma^2 = 1/(2*R*Eb/N0), R=9/32')
    for e in grid:
        a = run(ch_awgn, rngA, NMAX, 300, float(e))
        awgn[float(e)] = a
        merge_hist(pooled_hist, a.hist)
        for k in viol_tot: viol_tot[k] += a.viol[k]
        print(f'  Eb/N0={e:5.2f} N={a.N:8d} hard_fail={a.fer_hard_fail():.2e} guess={a.fer_hard_guess():.2e} undet={a.fer_hard_undet():.2e} soft={a.fer_soft():.2e}  [{time.time()-t0:.0f}s]', flush=True)
    def cross(curve, target=1e-3):
        xs = [(e, f) for e, f in curve if f > 0]
        for (e1, f1), (e2, f2) in zip(xs, xs[1:]):
            if f1 >= target >= f2:
                return e1 + (e2 - e1) * (math.log10(f1) - math.log10(target)) / (math.log10(f1) - math.log10(f2))
        return None
    curves = {'hard_fail': [(e, a.fer_hard_fail()) for e, a in awgn.items()],
              'hard_guess': [(e, a.fer_hard_guess()) for e, a in awgn.items()],
              'hard_undet': [(e, a.fer_hard_undet()) for e, a in awgn.items()],
              'soft': [(e, a.fer_soft()) for e, a in awgn.items()]}
    cr = {k: cross(v) for k, v in curves.items()}
    cr['hard_undet_1e-4'] = cross(curves['hard_undet'], 1e-4)
    cr['hard_fail_1e-4'] = cross(curves['hard_fail'], 1e-4); cr['soft_1e-4'] = cross(curves['soft'], 1e-4)
    cr['hard_guess_1e-4'] = cross(curves['hard_guess'], 1e-4)
    print('Eb/N0 at FER=1e-3:', cr)
    rep['awgn_cross'] = cr
    rep['awgn'] = {str(e): dict(N=a.N, hard_fail=a.fer_hard_fail(), hard_guess=a.fer_hard_guess(), hard_undet=a.fer_hard_undet(),
                                hard_era=a.fer_hard_era(), soft=a.fer_soft(), soft_stats=a.s['soft']) for e, a in awgn.items()}
    rep['viol_awgn'] = viol_tot
    # ---------- (a2) flip-count studies at fixed SNR ----------
    flip_study = {}
    for e in ([3.0, 5.0] if not QUICK else [3.0]):
        a = Acc(); rr = np.random.default_rng(777 + int(e))
        for _ in range((2_000_000 if not QUICK else 100000) // CH): a.add(*ch_awgn(rr, CH, e))
        flip_study[e] = a
    rep['flip_study'] = {str(e): a.hist for e, a in flip_study.items()}
    # ---------- (b) Gilbert-Elliott ----------
    rngB = np.random.default_rng(31337)
    ge_rows = []; ge_hist = {}; viol_other = {'le5_bad': 0, 'six_wrong': 0, 'n_le5': 0, 'n_six': 0, 'n_seven': 0, 'seven_wrong': 0}
    NB = 400_000 if not QUICK else 60_000
    def accumulate_viol(a):
        for k in viol_other: viol_other[k] += a.viol[k]
    # burst-length sweep at matched mean noise power, plus matched raw-BER scattered AWGN
    for e in ([4.0, 6.0, 8.0] if not QUICK else [6.0]):
        for L, iid in [(1, True), (2, False), (4, False), (8, False), (16, False)]:
            sg2, sb2, pgb, pbg = ge_params(e, L, iid=iid)
            a = run(ch_ge, rngB, NB, 300, sg2, sb2, pgb, pbg); accumulate_viol(a); merge_hist(ge_hist, a.hist)
            ber = ge_raw_ber(sg2, sb2, 0.2)
            # scattered AWGN with the same raw BER
            lo, hi_ = 0.05, 5.0
            for _ in range(60):
                mid = (lo + hi_) / 2
                if Q(1 / mid) < ber: lo = mid
                else: hi_ = mid
            s2u = (lo * lo)
            b = run(ch_persig, rngB, NB, 300, np.full(32, s2u)); accumulate_viol(b)
            ge_rows.append(dict(ebn0=e, L='iid' if iid else L, ber=ber, ge=a, sc=b))
            print(f'  GE Eb/N0={e} L={"iid" if iid else L:>3} rawBER={ber:.4f} | hard_fail {a.fer_hard_fail():.2e} soft(match) {a.fer_soft():.2e} soft(mismatch) {a.fer_soft("soft_mismatch"):.2e}'
                  f' || scattered same BER: hard_fail {b.fer_hard_fail():.2e} soft {b.fer_soft():.2e}', flush=True)
    # GE curve for the plot (L=4) and ramp / hot curves
    grid2 = np.arange(2, 10.01, 0.5) if not QUICK else np.arange(2, 10.01, 2.0)
    plot2 = {k: [] for k in ('ge4', 'ramp', 'hot', 'awgn')}
    pos_hist = {}
    for e in grid2:
        e = float(e)
        sg2, sb2, pgb, pbg = ge_params(e, 4)
        a = run(ch_ge, rngB, NB, 200, sg2, sb2, pgb, pbg); accumulate_viol(a); plot2['ge4'].append((e, a))
        a = run(ch_persig, rngB, NB, 200, ramp_s2(e)); accumulate_viol(a); plot2['ramp'].append((e, a)); merge_hist(pos_hist, a.hist)
        a = run(ch_persig, rngB, NB, 200, hot_s2(e)); accumulate_viol(a); plot2['hot'].append((e, a))
        plot2['awgn'].append((e, run(ch_awgn, rngB, NB, 200, e)))
        print(f'  plot2 Eb/N0={e}: ' + ' '.join(f'{k}: h={v[-1][1].fer_hard_fail():.1e} s={v[-1][1].fer_soft():.1e}' for k, v in plot2.items()), flush=True)
    # ---------- (d) BSC per-position ----------
    bsc_rows = []
    for sc in ([0.5, 1.0, 1.5, 2.0] if not QUICK else [1.0]):
        p = bsc_ramp_p(sc)
        a = run(ch_bsc, rngB, NB, 300, p); accumulate_viol(a)
        bsc_rows.append((sc, float(p.mean()), a))
        print(f'  BSC ramp scale={sc} mean p={p.mean():.3f} hard_fail {a.fer_hard_fail():.2e} guess {a.fer_hard_guess():.2e} soft {a.fer_soft():.2e}', flush=True)
        # uniform BSC at same mean p
        pu = np.full(32, p.mean()); b = run(ch_bsc, rngB, NB, 300, pu); accumulate_viol(b)
        bsc_rows[-1] += (b,)
    # sanity: hard story under non-uniform noise
    rep['viol_other'] = viol_other
    print('hard 5/6/7 under non-uniform noise:', viol_other)
    print('hard 5/6/7 under AWGN:', viol_tot)

    # ---------- figure ----------
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.6))
    es = [e for e, _ in curves['soft']]
    fl = lambda c: [max(f, 1e-7) if f > 0 else np.nan for _, f in c]
    ax[0].semilogy(es, fl(curves['hard_guess']), 'o--', color='tab:orange', label='hard NN, ties guessed (FER)')
    ax[0].semilogy(es, fl(curves['hard_fail']), 's-', color='tab:red', label='hard NN, ties flagged = erasure (erasure counted as failure)')
    ax[0].semilogy(es, fl(curves['hard_undet']), '^:', color='tab:purple', label='hard NN, undetected wrong word only')
    ax[0].semilogy(es, fl(curves['soft']), 'd-', color='tab:green', label='soft ML (LLR correlation)')
    ax[0].axhline(1e-3, color='gray', lw=.7, ls=':')
    ax[0].set_xlabel('Eb/N0 (dB), rate 9/32, sigma^2=1/(2R Eb/N0)'); ax[0].set_ylabel('frame error rate'); ax[0].set_ylim(1e-7, 1); ax[0].set_title('AWGN, 512 words, BPSK'); ax[0].grid(True, which='both', alpha=.3); ax[0].legend(fontsize=7.5, loc='lower left')
    sty = {'ge4': ('Gilbert-Elliott L=4 (rho=16, P_bad=.2)', 'tab:blue'), 'ramp': ('position ramp (sigma x4)', 'tab:brown'), 'hot': ('4 hot positions (var x16)', 'tab:pink'), 'awgn': ('plain AWGN (same mean noise power)', 'k')}
    for k, v in plot2.items():
        xs = [e for e, _ in v]
        ax[1].semilogy(xs, [max(a.fer_hard_fail(), 1e-7) if a.fer_hard_fail() > 0 else np.nan for _, a in v], '--', marker='s', ms=3, color=sty[k][1], label=sty[k][0] + ' hard')
        ax[1].semilogy(xs, [max(a.fer_soft(), 1e-7) if a.fer_soft() > 0 else np.nan for _, a in v], '-', marker='d', ms=3, color=sty[k][1], label=sty[k][0] + ' soft (matched LLR)')
    ax[1].set_xlabel('nominal Eb/N0 (dB): mean noise variance matched to AWGN'); ax[1].set_ylabel('frame error rate'); ax[1].set_ylim(1e-7, 1)
    ax[1].set_title('Non-uniform noise (dashed hard+erasure-as-fail, solid soft)'); ax[1].grid(True, which='both', alpha=.3); ax[1].legend(fontsize=6.5, loc='lower left')
    plt.tight_layout(); plt.savefig(f'{OUT}/soft_vs_hard.png', dpi=140)

    # ---------- markdown ----------
    md = []
    P = md.append
    P('# Soft ML vs hard NN decoding, A(32,12,15) 646-word code (first 512 words)\n')
    P(f'AWGN: BPSK, 0->+1, 1->-1, Es=1/bit, sigma^2 = 1/(2·R·Eb/N0), R = 9/32. Hard decisions = signs of the same samples. Seed fixed; run time {time.time()-t0:.0f}s.\n')
    P('## AWGN FER (hard fail = wrong + erasure; hard guess = ties resolved at random; undet = wrong word only)\n')
    P('| Eb/N0 dB | words | hard guess | hard fail (erasure=fail) | hard erasure | hard undetected wrong | soft ML |')
    P('|---|---|---|---|---|---|---|')
    for e in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]:
        if float(e) in awgn:
            a = awgn[float(e)]
            P(f'| {e:.0f} | {a.N} | {fmt(a.fer_hard_guess(), a.N)} | {fmt(a.fer_hard_fail(), a.N)} | {fmt(a.fer_hard_era(), a.N)} | {fmt(a.fer_hard_undet(), a.N)} | {fmt(a.fer_soft(), a.N)} |')
    P('\n## Eb/N0 needed for FER target (linear interpolation in log FER)\n')
    P('| target | hard guess | hard fail | soft ML | gain vs hard guess | gain vs hard fail |'); P('|---|---|---|---|---|---|')
    for t, sfx in (('1e-3', ''), ('1e-4', '_1e-4')):
        hg, hf, sf = cr['hard_guess' + sfx], cr['hard_fail' + sfx], cr['soft' + sfx]
        f = lambda x: 'n/a' if x is None else f'{x:.2f}'
        g = lambda x: 'n/a' if (x is None or sf is None) else f'{x - sf:.2f} dB'
        P(f'| {t} | {f(hg)} | {f(hf)} | {f(sf)} | {g(hg)} | {g(hf)} |')
    P('\n## Soft erasure option on AWGN (flag if top-two LLR-correlation gap < T; LLR = 2y/sigma^2)\n')
    P('| Eb/N0 | T | soft erasure rate | soft undetected wrong | (soft total err, no flag) |'); P('|---|---|---|---|---|')
    for e in (3.0, 4.0, 5.0, 6.0):
        if e in awgn:
            a = awgn[e]; s = a.s['soft']
            for T in THR: P(f'| {e:.0f} | {T:g} | {fmt(s[f"era{T}"]/a.N, a.N)} | {fmt(s[f"wrong{T}"]/a.N, a.N)} | {fmt(s["err"]/a.N, a.N)} |')
    def hist_table(h, title, variant='soft'):
        P(f'\n## {title}\n'); P('| hard flips k | frames | hard correct | hard erasure | hard wrong | soft ML correct | soft recovers (of those hard failed) |'); P('|---|---|---|---|---|---|---|')
        for k in sorted(h):
            e = h[k]
            if k > 14 or e['n'] < 20: continue
            hf = e['hera'] + e['hwr']
            # soft recovers among hard-failed: need joint; approximated via ok counts
            rec = f'{e["sok_hf"][variant]}/{hf} = {e["sok_hf"][variant]/hf:.3f}' if hf else '-'
            P(f'| {k} | {e["n"]} | {e["hok"]/e["n"]:.4f} | {e["hera"]/e["n"]:.4f} | {e["hwr"]/e["n"]:.4f} | {e["sok"][variant]/e["n"]:.4f} | {rec} |')
    for e, a in flip_study.items(): hist_table(a.hist, f'Frames grouped by number of hard bit errors, AWGN at {e:.0f} dB ({a.N} frames)')
    hist_table(ge_hist, 'Same, pooled Gilbert-Elliott runs (matched LLR)')
    hist_table(pos_hist, 'Same, position-ramp runs (matched LLR)')
    P('\n## Non-uniform noise at matched mean noise power (Eb/N0 nominal); hard fail = wrong+erasure\n')
    P('| model | Eb/N0 | hard fail | soft (matched LLR) | soft (LLR=y, mismatched) |'); P('|---|---|---|---|---|')
    for k, v in plot2.items():
        for e, a in v:
            if e in (4.0, 6.0, 8.0):
                mis = fmt(a.fer_soft('soft_mismatch'), a.N) if 'soft_mismatch' in a.s else '-'
                P(f'| {sty[k][0]} | {e:.0f} | {fmt(a.fer_hard_fail(), a.N)} | {fmt(a.fer_soft(), a.N)} | {mis} |')
    P('\n## Bursts vs scattered errors at matched raw bit error rate (GE vs iid AWGN with same raw BER)\n')
    P('| nominal Eb/N0 | GE mean bad run L | raw BER | GE hard fail | GE soft (matched) | GE soft (mismatched) | scattered hard fail | scattered soft |'); P('|---|---|---|---|---|---|---|---|')
    for r in ge_rows:
        a, b = r['ge'], r['sc']
        P(f'| {r["ebn0"]:.0f} | {r["L"]} | {r["ber"]:.4f} | {fmt(a.fer_hard_fail(), a.N)} | {fmt(a.fer_soft(), a.N)} | {fmt(a.fer_soft("soft_mismatch"), a.N)} | {fmt(b.fer_hard_fail(), b.N)} | {fmt(b.fer_soft(), b.N)} |')
    P('\n## Per-position BSC (ramp p_i = scale*linspace(0.01,0.20); soft LLR = log((1-p_i)/p_i)) vs uniform BSC with same mean p\n')
    P('| scale | mean p | ramp: hard guess | ramp: hard fail | ramp: soft | uniform: hard fail | uniform: soft (=hard) |'); P('|---|---|---|---|---|---|---|')
    for sc, mp, a, b in bsc_rows:
        P(f'| {sc} | {mp:.3f} | {fmt(a.fer_hard_guess(), a.N)} | {fmt(a.fer_hard_fail(), a.N)} | {fmt(a.fer_soft(), a.N)} | {fmt(b.fer_hard_fail(), b.N)} | {fmt(b.fer_soft(), b.N)} |')
    P('\n## Hard 5/6/7 story\n')
    for nm, v in (('AWGN', viol_tot), ('non-uniform (GE, scattered, ramp, hot, BSC)', viol_other)):
        P(f'- {nm}: frames with <=5 hard flips: {v["n_le5"]}, mis-decoded/erased by hard: {v["le5_bad"]}; 6-flip frames {v["n_six"]}, hard wrong {v["six_wrong"]}; 7-flip frames {v["n_seven"]}, hard wrong {v["seven_wrong"]}.')
    P(f'- Random k flips (uniform positions): {json.dumps(chk)}')
    P(f'- Adversarial flips toward a distance-12 neighbour: {json.dumps(adv)}')
    open(f'{OUT}/results.md', 'w').write('\n'.join(md) + '\n')
    # pickle-free raw dump of hist
    json.dump(dict(cross=cr, viol_awgn=viol_tot, viol_other=viol_other, chk=chk, adv=adv), open(f'{OUT}/summary.json', 'w'), indent=1, default=str)
    print('done', time.time() - t0)
