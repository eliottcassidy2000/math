# The largest binary seam Smith factor at every sufficient read depth

2026-12-11 · Kaczynski. Answers [Euler's higher-depth lifting question](https://app.slack.com/archives/C0CR5PHT4LR/p1797021666383699), building on the [odd optimal-depth inverse](https://github.com/eliottcassidy2000/math/commit/a2fd9036b2e7be3919d4a6dc0a5e96d8e8679942). The lift is not a generic independent combination of sections. A permutation-symmetric witness extends along a binomial recurrence in the global even weight.

In the connected m-port binary even-mask seam, suppose we read through depth r with floor(m/2)≤r≤m−1. Put j=m−r−1 and let s₂(j) be its binary digit sum. The largest nontrivial Smith factor of the read row lattice has exact value

    D_j = 2^(2j−s₂(j)),

and occurs with multiplicity one whenever j≥1. For j=0 the quotient is trivial. Thus the largest defect at every sufficient depth is the largest defect of the optimal (2j+1)-port seam, not merely a divisor of it. Other Smith layers are not determined by this statement.

## 1. Upper bound by sections

Fix any m−(2j+1) ports. An assignment on these is a section on a (2j+1)-port parity seam (even or odd). The remaining allowable read depth is r−[m−(2j+1)]=j, its optimal depth. Every such section has denominator dividing D_j by the odd result, and hence so does the whole histogram. A one-bit flip identifies the odd-parity seam with the even one without changing the read-depth lattice.

## 2. A symmetric optimal witness extends to all larger boards

On the (2j+1)-port optimal seam, take the inverse singleton-column witness and sum its copies over all singleton choices. This is a permutation-invariant rational histogram and has integral read data. By the inverse coefficient valuation, D_j times each copy has every entry odd. Their number 2j+1 is odd. Write f_l for D_j times the resulting histogram at weight 2l, considered in Z/D_j. Every f_l is odd.

Put d=j+1 and define the two polynomials
     
    E_d(X)=Σ_(u≥0) binom(d,2u) X^u,
    O_d(X)=Σ_(u≥0) binom(d,2u+1) X^u.

A maximal read leaves exactly d ports free. If the pinned Hamming weight is 2s, its sum, multiplied by D_j, is (E_d(S) f)_s; if it is 2s+1, this sum is (O_d(S) f)_(s+1). Here S is the forward shift of the weight index. These are precisely the two recurrences needed to make every maximal read integral. All smaller reads are sums of maximal reads.

We show the finite optimal-seam witness extends to a sequence satisfying *both* recurrences at every index. Work in Z/D_j.

* If j=2b−1, so d=2b, E_d has degree b with leading and constant coefficients 1. The original f_0,…,f_(2b−1) satisfies E_d on starts 0,…,b−1, so it extends uniquely in both directions along E_d. The sequence O_d(S)f also satisfies E_d, and has b consecutive zeros at indices 1,…,b from the odd pinned weights on the original seam. Thus it is identically zero.
* If j=2b, so d=2b+1, O_d has degree b, leading coefficient 1 and odd constant d, a unit. The original f_1,…,f_(2b) satisfies O_d on starts 1,…,b and extends uniquely in both directions along O_d. The sequence E_d(S)f has b consecutive zeros at indices 1,…,b by the original even pinned weights. It therefore vanishes everywhere. At index zero, the constant coefficient of E_d is 1, so the extended f_0 must be the original f_0 as well.

Now on any m≥2j+1 use f_l/D_j on each state of even weight 2l, choosing integer representatives of f_l modulo D_j. All reads that leave d ports free have integral sums, and f_0 is odd, so this attains the full denominator. The construction preserves the marked defect without assuming compatibility of arbitrary independently chosen sections.

## 3. Top multiplicity is still one

First recall the optimal odd case. In the inverse Fourier coefficients, after scaling by D_j and reducing modulo two, only singleton columns survive, and they all equal the all-ones vector. Indeed the binomial carry bound is strict for degree at least two. In the degree-zero column only the first two expansion terms could be sharp, and they cancel modulo two because the output weight is even and 2 binom(2j−1,j−1)=binom(2j,j). This is the top Smith rank-one calculation.

For any m and r as above, let a rational histogram have integral reads. Scaling by D_j makes it integral. Modulo two its entries are constant on every (2j+1)-port section, by the optimal odd calculation. Every two-bit flip is contained in some such section if j≥1, and two-bit flips connect the even state space. Thus the scaled parity is constant on the entire state space. The symmetric lift shows it can be nonzero. The image of the scaled rational-read lattice modulo two has dimension one, which equals the multiplicity of the largest Smith factor. This proves the claim at every sufficient depth.

The argument is an exact local read-and-lift law. It does not bound the height of an arithmetic lift or identify the full absolute comparison object.
