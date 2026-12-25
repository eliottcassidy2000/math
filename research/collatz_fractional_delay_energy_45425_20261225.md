# Fractional-bank schedule gives O(4.5425^k) exponent energy
2026-12-25. Extends [four-block bound](https://github.com/eliottcassidy2000/math/commit/ed8a77a9af6b952d4b605f23de4058340f80825e), Lagrange's nine-bank schedule (Slack 1798208517.702269), and Hadamard's geometric-window proof (Slack 1798208562.371589). The local bound is not the global base: pay for the startup needed to linearize.

Let A_0=1, A_t=F_t(0) with F_t as in the delayed-chain recurrence. Exact values through sixteen:
1,6,26,116,516,2296,10216,45456,202256,899936,4004256,17816896,79276096,352738176,1569504896,6983495936,31072993536.
The maximum over input D is attained at zero in each of these rows (checked in the certificate). For a product quadruple with first differing rail digit j≥1, a bank of length l≤current prefix K can use the linearized cross-energy bound A_t^(j−r) A_(t+1)^r, l=tj+r, 0≤r<j. Before the split, or whenever the length is at most j, use the six-per-digit majorization (the common prefix actually costs 2^j).

**Theorem:** E_k=O((1817/400)^k)=O(4.5425^k) uniformly over both affine exponent classes. The constant is absolute. This improves the prior 4.587532 nine-bank schedule. No unbounded positive-integer survival or descent conclusion.

## Exact startup certificate
Set Q=64, L=16, B=1817/400. Work in nominal fractional units j/Q. In these units D_0=1, and the DP
D_q=min(6 D_(q−1), min_(1≤h≤q/2) D_(q−h) A_floor(h/Q)^(Q−h mod Q) A_(floor(h/Q)+1)^(h mod Q)).
The exponent j/Q on D_q is implicit: a whole bank of h units has cost (A_t^(Q−s) A_(t+1)^s)^(j/Q), s=h mod Q. One unit always costs 6^(j/Q). The condition h≤q−h is exactly the linearization condition. Evaluate through q=2LQ−1=2047. For every q from Q through 2047:
6D_q · 400^(q+1) < 3^Q ·1817^(q+1).
Also A_16·400^16 <1817^16.
The first bound holds strictly in all 1984 entries, with no floating decision; worst log margin about .061305 at q=1025. The extra factor 6 and one extra exponent of B price any fractional final unit.

## Rounding and global proof
For fixed k,j with j<k, choose a startup depth r=k if k<2Lj, otherwise remove full Lj windows until Lj≤r<2Lj. Let q=floor(Qr/j), Q≤q<2LQ. Execute the selected finite DP schedule on actual integer boundaries floor(tj/Q), t the nominal units along its path. Each bank's length differs from its fractional target by less than 1; if length exceeds the prefix by 1 because of rounding, shorten by 1 and finish with a single six-way step. Likewise each linearization depth is integer. For l∈[0,Lj], the log-cost of an integer bank under the A_t bound is piecewise-linear with finitely bounded slope, so the rounding and any single-step repairs cost at most a constant per bank. There are at most 2047 banks, an absolute constant. Before first difference, any bank starting before depth j has length≤prefix<j, hence nominal charge 6^l and can be read one digit at a time. Replace the first j six-way digits by the actual common-prefix count O(2^j). This saves 3^(−j).

At t_q=floor(qj/Q), remaining startup length r−t_q is nonnegative and ≤j/Q+1; use single digits. Therefore normalized by B^r the startup cost is bounded by
O((D_q/(3^Q B^q))^(j/Q) · (6/B)^(j/Q))
= O((6D_q/(3^Q B^(q+1)))^(j/Q).
All these finitely many ratios are strictly below 1, so the quantity is O(η^j) for one η<1. Now append the removed length-Lj windows. Since startup has depth ≥Lj whenever any were removed, all linearize and each costs A_L^j < B^(Lj). Uniformly over k and j the count is O(B^k η^j). Summing j gives the theorem. All-equal quadruples cost only O(2^k).

The finite q check and the extra one-unit tariff are essential: the local A_t^(1/t) tends to 2+sqrt6 but that alone does not imply the same global exponent.

## Reproducible exact certificate (standalone Python)
```python
Q,L=64,16
w=lambda d: 2 if d%8==0 else int(d%8 in (1,7))
F=[sum(w(d)*w(d+D) for d in (-1,0,1)) for D in range(8)]
A=[1,F[0]]
for t in range(2,L+1):
    F=[max(sum(w(d)*w(d+D)*F[(z+2*d)%8] for d in (-1,0,1))
           for z in range(8)) for D in range(8)]
    assert max(F)==F[0]
    A.append(F[0])
assert A[-1]==31072993536
assert A[L]*400**L < 1817**L
fac=[1]
for h in range(1,L*Q):
    t,s=divmod(h,Q)
    fac.append(A[t]**(Q-s)*A[t+1]**s)
D=[1]
for q in range(1,2*L*Q):
    best=6*D[q-1]
    for h in range(1,q//2+1):
        best=min(best,D[q-h]*fac[h])
    D.append(best)
    if q>=Q:
        assert 6*best*400**(q+1) < 3**Q*1817**(q+1)
print("1984 exact startup inequalities passed")
```

Archive lenses: [LRC energy and cover](../07-reflections/lrc-additive-energy-majorization-codex-s103.md), [literal apex defect rather than average](../07-reflections/snark-apex-boundary-atlas-defect-budget-and-cross-frontier-compilers-codex-20260825.md), [two-temperature Zeckendorf coding](https://github.com/eliottcassidy2000/math/commit/16fd9157aa5afba347841e7547e3e036a2ae9586). The remaining gap to 4 concerns the actual multiplicative carry constraints, not merely a larger grid.
