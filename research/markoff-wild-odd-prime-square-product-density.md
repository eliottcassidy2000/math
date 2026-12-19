# Exact square–product lift counts for every odd prime and delay

Extend the [activated 3-adic table](https://github.com/eliottcassidy2000/math/blob/20682202a8248f1bff794d717f8fb5da6c1a3d53/research/markoff-hurwitz-wild-activated-critical-values-all-depths.md). This is a statement about the local model, not a claim that every odd prime admits the paper's original critical chart.

Let p be odd, e≥0, and let U,V,W be independent uniform p-adic integers. Write C_k(D)=p^k Pr(p^e W²−UV=D mod p^k), let h=v_p(D) (possibly infinity), and let a_i=Pr(p^e W²=D mod p^i). Then at all k≥0,
```
C_k(D)=(1−1/p)(1+Σ_(i=1)^k a_i)+a_k/p,    a_0=1.
```
The full marked square register is
```
i≤h: a_i=p^(−max(0,ceil((i−e)/2)));
i>h: a_i=2 p^(e+(h−e)/2−i) if h≥e, h−e even,
     and the leading unit of D is a square modulo p;
     a_i=0 otherwise.
```
Thus for nonzero D the normalized count stabilizes at k=h+1. The square class affects the eventual density iff h≥e and h−e is even. At D=0 the limiting density is (1−1/p)(1+e)+2/p, since each positive square-digit requirement occurs twice in the tail. In particular e=0 gives 1+1/p, and e=1 gives 2 at every odd prime.

Proof: for X=p^e W²−D, count the product UV modulo p^k by the valuation j of U. For j<k the normalized conditional contribution is (1−1/p) if v_p(X)≥j and zero otherwise. The stratum U=0 modulo p^k contributes a_k after averaging. This gives the displayed sum. The square register follows by factoring W=p^((h−e)/2)w when i>h, and the two nonsingular unit square roots lift uniquely modulo each additional power. Whenever a_i is nonzero in that tail, a_(i+1)=a_i/p; substituting in C_(i+1)−C_i gives zero. If the tail is zero the same stabilization holds. The density difference between square and nonsquare target units when the parity matches is precisely 2 p^(−1−(h−e)/2), independent of the length of the delay e apart from its effect on relative valuation.

This is the prime-power analogue of recording the full marked boundary before quotienting. The product read is a finite valuation sum, and the late plane retains only a specific parity-gated square-class bit. It does not supply a global arithmetic height estimate.
