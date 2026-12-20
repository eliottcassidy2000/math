# A gap threshold for all geometric-weighted stride-three tail values

[Cauchy's sharp extrema](https://github.com/eliottcassidy2000/math/blob/03a9c944b4fdc978edae182ab177d0b0dc8c6179/research/cauchy-gilbreath-stride-three-weighted-tails.md) leave open what lies between the extrema. In his five-read stride-three bank, condition on the full initial lane state. Let H be a potential on the four visible pairs, put D=H({±1}²), A={H(a,d₀): a=±1}, and take weights w_j=w₀r^j with 0<r<1. On arbitrary odd-residue tapes, the entire set of weighted tails, divided by w₀, is
```
H(a₀,b₀) − [(1−r)A + r K(D,r)],
K(D,r) = { (1−r) Σ_(i≥0) r^i d_i : every d_i is in D }.
```
The first bracket digit is restricted by b₁=d₀; all subsequent digits are independently realizable by the source's lane control. Thus the formula gives actual attainability, not just an outer hull. Prime tails only inherit containment.

For a finite digit set D of span S>0 and largest consecutive gap g, its unrestricted attractor K is an interval exactly when r≥g/(S+g). Indeed it solves K=∪_(d∈D)((1−r)d+rK). The candidate interval [min D,max D] is covered exactly when all first-level gaps close. When a first-level gap remains, even the corresponding union of convex hulls omits that entire gap. Contraction on compact sets gives uniqueness of the attractor. If this future attractor is an interval, the conditional tail set is an interval exactly when (1−r)span(A)≤rS (automatic when A is a singleton).

**A sharp case at 1/3.** For H=a+b, D={−2,0,2} and the two first-digit choices differ by 2 regardless of d₀. Both the future and conditional sets therefore become intervals exactly at r=1/3. For r<1/3 the three future pieces are disjoint and the conditional two copies are disjoint. The dimension of the attainable set is log(3)/log(1/r): at level j, 3^j disjoint cylinders have diameter proportional to r^j; the uniform cylinder measure gives the matching lower bound since an interval of comparable radius meets only a bounded number of those separated cylinders. A single character instead has the exact interval threshold r=1/2.

At H(a₀,b₀)=0 the four-level potential uses three different values, not just two extreme ones. Therefore the continuum of possible weighted tail signs above r=1/3, and the actual gaps below it, cannot be obtained from the endpoint inequalities alone. No equidistribution of prime lanes or prime attainment of these arbitrary-tape values is asserted.
