# Just halves at characteristic two: the missing swap register has even/odd clocks

This is a characteristic-two comparison of the actual swap-fixed gluing law at q=7 and its Bernoulli type register (Euler/Kaczynski, Dec 21), not an assertion that the hypothetical Moore graph has a characteristic-two realization of the entire gluing construction. It makes the older [naturals adjoined with halves](../05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) seam exact: at odd characteristic (x+y,x−y)/2 separates two eigenshores, but at 2 the swap's difference operator carries the information that cannot be read as independently selectable halves.

Let q be a power of 2 and V have even dimension n=2m with nondegenerate symmetric bilinear form B. On V⊕V use B⊕B; let S(x,y)=(y,x). A gluing here means an n-dimensional totally isotropic space L with S(L)=L. Write D=ker(S−1)=im(S−1), the diagonal, identified with V. Write K=L∩D and P=(S−1)L, also viewed inside V. If dim P=r then dim K=n−r; isotropy forces P⊂K^⊥, hence P=K^⊥, and swap-invariance P⊂K. Thus P is totally isotropic in V.

## The missing comparison coordinate is a symmetric map

Every such L has the exact presentation
L={(x,x+p): p∈P, x mod K=f(p)}
where f:P→V/K is linear. The pairing identifies V/K with P*, so f is equivalent to a bilinear form b_f on P. Since P is isotropic,
(B⊕B)((x,x+p),(y,y+p'))=B(x,p')+B(p,y)=b_f(p,p')+b_f(p',p).
Therefore L is isotropic iff b_f is symmetric. Conversely every isotropic P and symmetric b_f gives a unique swap-fixed L. No choices of lifts survive in this classification.

For alternating B, let I_r(2m) count r-dimensional isotropic subspaces in the symplectic V:
I_r(2m)=∏_{i=0}^{r−1}(q^{2m−2i}−1)/(q^{r−i}−1).
The exact count in type r is
W_r=I_r(2m) q^{r(r+1)/2}, 0≤r≤m.
The diagonal of b_f is independently selectable, precisely r additional F_q registers.

If B is the polar form of a nonsingular quadratic form Q, require L totally singular for Q⊕Q. Then Q(x)+Q(x+p)=Q(p)+B(x,p), so the diagonal b_f(p,p) is prescribed by Q(p). On P the function Q is additive and q-semilinear (square homogeneous), which supplies exactly the r diagonal constraints. The remaining off-diagonal symmetric entries are arbitrary. This gives
W'_r=I_r(2m) q^{r(r−1)/2},
independent of the quadratic form's Arf invariant. The factor W_r/W'_r=q^r is the seam information lost on requiring the quadratic gluing; in particular this is not merely total-dimension arithmetic.

## Nonalternating dot-product shores, the characteristic-two version of the named 84-dimensional comparison

For standard dot product B on dimension 2m, an isotropic P lies inside H={x:Σx_i=0}. The restriction of B to H is alternating, with radical R spanned by all ones. H/R is symplectic of dimension 2m−2. An r-space P avoiding R lifts an isotropic r-space from the quotient in q^r ways; one containing R lifts an (r−1)-space uniquely. Consequently the exact dot-gluing type count is
W''_r=[q^r I_r(2m−2)+I_(r−1)(2m−2)] q^{r(r+1)/2}.
Here impossible dimensions count zero. Cancellation of the product expressions yields
W''_r/W'_r=(q^{2m}−q^r)/(q^{2m}−1)=1−(q^r−1)/(q^{2m}−1).
Hence the dot-product and quadratic type laws agree in total variation up to O(q^{−m}), with a precise per-type correction; their gluing counts are distinct. The original swap eigenshore decomposition fails in characteristic two, but its information becomes P plus the symmetric comparison map.

## The even and odd legs are an exact limiting probability decomposition

Put d=m−r, the defect from the full isotropic dimension. From the product formula,
W_(m−d)/W_m=∏_{j=1}^d (1−q^{−(m−j+1)})/(q^{2j}−1).
As m→∞ the limiting weights are a_d=1/∏_{j=1}^d(q^{2j}−1). For W' they are q^d a_d. The error in either normalized distribution is O_q(q^{−m}), since 1−∏(1−q^{−(m−j+1)})≤q^{-m}(q^d−1)/(q−1), and the rapidly decreasing weights have bounded exponential moments; the omitted d>m tail is even smaller. The dot law shares the quadratic limit.

Euler's elementary q-binomial product (or expand via selecting distinct nonnegative indices) gives
Σ a_d z^d=∏_{j≥1}(1+z q^{−2j}),
Σ q^d a_d z^d=∏_{j≥1}(1+z q^{−(2j−1)}).
After normalization these are probability-generating functions. Thus:
- the bilinear swap-defect tends to independent Bernoulli sum with rates 1/(1+q^{2j}), j≥1 (even leg);
- the quadratic and dot swap-defects tend to independent Bernoulli sum with rates 1/(1+q^{2j−1}), j≥1 (odd leg).
Convolving these two laws and adding a single independent fair bit produces exactly the full infinite-clock type law ∏_{i≥0}(1+z q^{-i})/(1+q^{-i}) that arose for odd-characteristic swap-fixed pairs, evaluated formally at the same q. This is a same-parameter probabilistic identity, rather than an identification of even- and odd-characteristic geometry. No finite field can have both characteristics.

For q=2,m=42:
bilinear defect d=0,1,2 have probabilities 0.737512254,0.245837418,0.016389161;
quadratic/dot defect d=0,1,2 have probabilities 0.568698946,0.379132630,0.050551017 (rounded).
Exact counts have 545 decimal digits (bilinear) and 532 (quadratic and dot). The independent even and odd legs recover a full clock that neither can read alone.

Scope: this is an exact finite-field type classification and a limit law, not a proof of the existence of Moore-57 nor of arithmetic absolute shtukas. It supplies a direct gluing model for the parity fold, including the half-coordinate that cannot be independently read in characteristic 2.