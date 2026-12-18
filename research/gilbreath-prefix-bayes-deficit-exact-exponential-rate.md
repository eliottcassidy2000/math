# Exact exponential rate of the cap-three prefix Bayes deficit

This continues [the exact prefix recursion](https://github.com/eliottcassidy2000/math/blob/6d89502d317a52597abdb0c6beea1162d351afa2/research/gilbreath-switching-law-prefix-bayes-deficit.md). Put (d_m=TV-TV_m) and (h(a)=E[(R-a)_+]). Then (3^m d_m=(T^m h)(1)), where (Tf(a)=f(a-1)+f(2a)) with (f(0)=0). The register (a) is a signed-distance-to-threshold carry; unlike a one-cutoff read, it composes in order. This is an operator on the synthetic switching law, not a statement about the prime wall.

**Result.** Let (T_N) kill states above (N), and let (ho_N) be its Perron root. Then
[
lim_{m	oinfty} d_m^{1/m}=rac{lim_Nho_N}{3},
qquad
1.482146220lelim_Nho_Nle1.482146222.
]
Thus the remaining advantage falls by an asymptotic exponential factor of about 0.494048740 per bit.

## Why a finite cutoff recovers the exponent

Use the space of sequences with (f(a)/(4/5)^a	o0), under the weighted sup norm. Write (T=D+B), the decrement and doubling operators. The norm of (D) is (5/4). Doubling is compact: on weighted coordinates (B) only reads position (2a) and multiplies by ((4/5)^a). The tail (h) belongs to the space by the [exponential moment at (t=log 2)](https://github.com/eliottcassidy2000/math/blob/c35cb578cd62b9ea63f2eefee9172098b2fca7bb/research/gilbreath-cap-three-density-relative-to-biased-bits.md), which gives (h(a)=O(2^{-a})).

If (P_N) restricts to the first (N) states, the operators (D+P_N B P_N) converge to (T) in operator norm. They are block triangular, with the finite head (T_N) and a tail of norm (5/4). A spectral point of (T) on its spectral circle, if outside radius (5/4), is an isolated eigenvalue of finite multiplicity by compact perturbation theory. Its Riesz projection stays nonzero under these norm approximations (use a small contour isolating the point). Thus (liminf_Nho_Nge r(T)) in that case. The reverse inequality follows because (T_N^m) on nonnegative inputs is dominated by (T^m). The lower certified bound below ensures (r(T)>5/4).

For even (Nge4), (T_N) is irreducible: from 1 go to 2, then move up through the even states by first reaching (a/2) and doubling to (a), or down to reach odd states. It is aperiodic since state 1 has returns of lengths 2 and 5: (1,2,1) and (1,2,4,3,2,1). As (h) is strictly positive, the Perron theorem on every finite head gives (liminf (T^m h)(1)^{1/m}geho_N). The weighted norm and spectral radius formula give the opposite (limsuple r(T)). This proves the limit.

## Reproducible rational bounds

Use (N=64). Below is complete Python replay. Floating point proposes the weights, but only the subsequent exact rational checks certify them. The lower vector is zero beyond the cutoff. The upper vector decays geometrically there; its tail ratio (Tv(a)/v(a)=5/4+(4/5)^a) is already smaller than the bound. The upper vector dominates (h) up to a constant, so gives an upper bound by direct iteration, even without spectral theory.

```python
from fractions import Fraction as F
N = 64
q = F(4, 5)

def weights(upper):
    v = [0.] + [1.]*N
    for _ in range(1200):
        w = [0.] + [v[a-1] + (v[2*a] if 2*a <= N else
              v[N]*.8**(2*a-N) if upper else 0.) for a in range(1, N+1)]
        v = [x/w[1] for x in w]
    z = [round(x*1e36) for x in v]
    assert all(x > 0 for x in z[1:])
    def g(a):
        return z[a] if a <= N else z[N]*q**(a-N) if upper else 0
    bound = F(1482146222 if upper else 1482146220, 10**9)
    for a in range(1, N+1):
        error = g(a-1)+g(2*a)-bound*g(a)
        assert error <= 0 if upper else error >= 0
    if upper:
        assert 1/q + q**(N+1) < bound

weights(False)
weights(True)
```

This combines the marked Collatz-style carry with the finite-core/tail split used in the Erdős 50 discussion: the tail here contracts in a weighted norm, so the finite head decides the exponential rate. No such tail contraction for actual primes is asserted.
