# Erdős #367: the metric threshold when the split is chosen after seeing a Pell hit

This extends the [fourth-log result](https://github.com/eliottcassidy2000/math/blob/d5f2315637c3aa86b10e098efe70b217d021ac6d/research/erdos367-metric-pell-fourth-log-all-allocations.md). That result works for *each prescribed allocation* of the spare Pell preload between the sites. Here the allocation may be chosen after the witness. This changes the metric threshold by a full factor of the valuation depth, and the marked construction has both a convergence and a divergence result.

Use the notation of the cited result: a=2+√3, T_e=5^(e+1), H_e=6T_e. A calibration hit is a positive m with m≡3 mod 6 and m≡5^e mod T_e, within 1/8 of
```
  2^(j+1) λ + (2−2δ(1+λ)/3) log(T_e)/log(a),    0≤δ≤1.
```
Let G(e)>0 with G(e+1)/G(e)→1. For almost every λ>0:
* If Σ 1/(eG(e)) converges, only finitely many e have **any** allocation hit at 1≤j≤floor(H_e/(e²G(e))).
* If that series diverges, infinitely many e have an allocation hit at J_e≤j<2J_e, where J_e=floor(H_e/(e²G(e))).

Constant factors in the window do not affect the convergence claim. With prescribed fixed δ the analogous threshold is H_e/(eG(e)): replace widths comparable to e below by constant widths. The flexible theorem does not apply to a prescribed δ, or to routes outside this particular marked Pell calibration.

## Why a flexible allocation widens exactly one address interval

On a compact dyadic interval of positive λ put X=2^(j+1)λ+2log(T_e)/log(a). Varying δ sweeps the target from X down by (2/3)(1+λ)log(T_e)/log(a). Therefore the admissible interval for X−m contains [0,c e] and is contained in [−1/8,C e], for absolute positive constants on our compact interval. The allowed m form a single residue class modulo H_e. The address intervals are genuine periodic strips in λ of width comparable to e·2^(−j), spacing H_e·2^(−j), for the inner and outer constant-width-in-X bounds. This argument uses the actual continuum of allocations, not a union over infinitely many separate null sets.

## Convergence and divergence

For convergence, m≥5^e forces 2^j≫H_e at any candidate hit, by the compact upper bound on λ and the O(e) offset. In that range, the measure of each outer periodic event on the compact interval is O(e/H_e), counting the two possible clipped strips as well as complete periods. Union over j≤J_e and ordinary Borel–Cantelli give the upper assertion. The same proof for fixed δ uses the affine slope 2^(j+1)−(2δ/3)log(T_e)/log(a), which is comparable to 2^j on that range.

For divergence work with inner strips, keep only complete strips in each preceding-stage cell I and then only dyadic subcells of depth j+8 wholly inside those strips. The retained intervals have length comparable to e·2^(−j). The previous-stage partition has depth at most 2J_(e−1)+8 and J_e/J_(e−1)→5. Hence each current j sees many periods in each previous cell, and its conditional probability is comparable to e/H_e. For j<k, each retained interval at j has conditional probability O(e/H_e+2^(j−k)) of lying in the event at k: count complete periods of the k-event and bound the two clipped pieces by one strip width each. The interval length in the denominator is comparable to e·2^(−j), so the second term is 2^(j−k), with no e loss. For Z hits in the block this gives
```
E(Z | I) ≍ J_e e/H_e,
E(Z² | I) ≪ J_e e/H_e + (J_e e/H_e)².
```
Conditional Cauchy–Schwarz gives hit probability ≫min(1,J_e e/H_e). Since J_e e/H_e ≍1/(eG(e)), divergence and multiplication of conditional miss bounds give infinitely many successes. For a prescribed δ one uses the same proof with fixed strip width, retaining an internal fixed-width subinterval so that the dyadic cell rounding is smaller than the tolerance. All constants are uniform on the compact interval; a countable dyadic cover yields the stated metric result.

## Arithmetic interpretation

For G=1 the flexible window has T_e ≍ j(log j)², while the earlier simultaneous prescribed-allocation window gives T_e ≍ j log j. Inserting this into the cited paper's deterministic transfer, with δ now chosen per witness, yields joint gain (log N)^(3/2)·log_3(N)·(log_4(N))²/(log_2(N))³ over the base product N^(3/2) along this family. The allocation of the last factor between the two sites need not converge or obey a prescribed proportion. The convergence half applies only to this marked preloading method and is not an upper bound on B3(N)B3(N+1) or a resolution of #367.
