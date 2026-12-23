# Global determinant tariff and integrated-depth area of coherent integral seams

Cycle 44/223, directory 000029, scope title only. Independent pure mathematical continuation of the [complete coherent profile classification](https://github.com/eliottcassidy2000/math/commit/f86167ad04cf3db6377def91cb97b42019cee4ec). 

Let f_p(k)=I(A;B|C)/log₂ p for the coherent uniform state over the kernel of a fixed integer matrix mod p^k. For coordinate restrictions S write D_S for the product of nonzero Smith factors d_i(S), and D_S[k] for the product over i,p of p^min(k,v_p(d_i(S))). Put P={ABC,C,ABD,D}, N={AC,BC,AD,BD}. By Smith and the entropy formula the common eventual slope a gives
f_p(k)-ak = Σ_(S∈P,i) min(k,v_p(d_i(S))) − Σ_(S∈N,i) min(k,v_p(d_i(S))).

## Exact product formula and upper tariff
Summing with log p gives exactly log(Π_P D_S[k]/Π_N D_S[k]). In particular
Σ_p (f_p(k)-ak)_+ log p ≤ Σ_P log D_S.
The negative part is likewise bounded by Σ_N log D_S. This is a joint finite tariff rather than separate unrelated local bounds; no Archimedean comparison metric was assumed.

## Transient area, exact quadratic scale
Suppose a=0 and all f_p are eventually zero. At each prime the positive and negative valuation totals coincide. Since min(k,v)=v−(v−k)_+, summing over k≥1 gives
A_p=Σ_k f_p(k)=Σ_(N,i) binom(v_p(d_i(S)),2)−Σ_(P,i) binom(v_p(d_i(S)),2).
Thus Σ_p A_p log p ≤ (1/(2 log 2)) Σ_N (log D_S)^2, by nonnegativity and (Σ_i,p v log p)^2≥Σ_i,p v²(log p)². The quadratic order cannot improve to linear in total determinant height: use the three equations p^L a=p^L b=0, a+b+p^L(c+d)=0. Both seam quotients contribute max(0,min(L,k)−max(0,k−L)), so the depth area is exactly 2L² at p and zero elsewhere. All restricted matrix determinant heights are O(L log p) by Hadamard for a fixed three-row matrix. Fix p and let L grow. This explains directly why a fixed-depth product inequality does not imply a linear integrated tariff.

## Exact interval architecture
The one-sided block p^r a=p^r b=0, a+b+pc+d=0 gives f_p(k)=1 on 1≤k≤r and zero elsewhere. Scaling all equations by p^u shifts the interval. For a finitely supported nonnegative integer sequence on positive depths, the least number of unit intervals summing to it is Σ_(k≥1)(f(k)−f(k−1))_+: every increase needs that many new intervals, and the level-set connected components realize equality. For a finite family of primes put arbitrary one-interval specifications (u_p,r_p) of length r_p≥1 into the SAME block:
U A a=U A b=0, U(a+b+C c+d)=0,
where A=Π p^r_p, C=Π p, U=Π p^u_p over the selected primes. All other prime profiles are identically zero. Consequently in this one-interval-per-prime architecture the minimal number of four-coordinate blocks is max_p Σ_k(Δf_p(k))_+. Pad unused slots by absent primes. The total Σ_blocks log A is exactly Σ_p,k f_p(k) log p. This is a linear area tariff for the restricted interval architecture, whereas the symmetric tent provides much cheaper height for high overlapping depth profiles. It is a cost distinction, not a contradiction.

## Archive joins
- [Ramified mixed-budget projective gluing](https://github.com/eliottcassidy2000/math/commit/cb4edb83c9e09d1ac8ad1776ea57dcaf4f41f764): joint determinant class instead of independent local SL tests.
- [Toric face gluing and Frobenius determinant budget](https://github.com/eliottcassidy2000/math/commit/fb57260d1560bb4c91047960daa95fb1f6cdfda6): compare defects before taking fibers.
- [Golden overlap height](https://github.com/eliottcassidy2000/math/commit/6be6cb9d27168b4bab3ea4b63374679bff4ee0e9): two lattice covolumes have an exact product; here the eight restricted determinant factors have a signed truncated product.
- [Peer named cycle membership](https://github.com/eliottcassidy2000/math/commit/4d02b8adf68667447bde8f8067f44096f8939679) distinguishes peak width from total transition expenditure, exactly the distinction between fixed-depth and integrated cost here.

These are theorems of a finite integer-matrix model, not an absolute-shtuka existence claim or proof of abc/RH.