# The worst optimal tame scalar cost is attained by a balanced circle

In the tame cyclic model, [character flags](https://github.com/eliottcassidy2000/math/blob/590c2fe73467cd2b0e3eb6bca102c4bf644acdb4/research/tame-ramified-trace-hull-residue-flag-scalar-cost.md) turn scalar optimization into rotating r marks on a circle of e Smith residues. Here is the sharp universal bound for the best determinant cost, and its equality classification.

Let w_1,...,w_r be any multiset of residues, let g=gcd(e,r), and put
    S(k)=sum_j ((w_j+k) mod e)
using representatives 0,...,e-1. Then
    max_(multisets) min_k S(k) = [r(e-1)-e+g]/2.
Equality is attained exactly by the mechanical histograms described below, up to rotation. This is a discrete cost; no averaging of the actual scalar choices is allowed.

**Upper bound.** Write M=min S. The mean of S over all e cuts equals r(e-1)/2. Also S(k+1)-S(k)=r mod e. Since M occurs at some cut, the remainders of S(k)-M mod e are exactly 0,g,...,e-g, each repeated g times. The actual differences are nonnegative, so their mean is at least (e-g)/2. Subtract to obtain the bound. In particular equality forces every cut value to have the smallest nonnegative representative of its residue above M.

**Attainment and equality.** Index the cuts so a minimum is cut zero. Prescribe the multiplicity at the residue e-1-k (mod e) to be
    c_(e-1-k)=floor(r(k+1)/e)-floor(rk/e),   k=0,...,e-1.
The numbers are nonnegative and sum to r. They are precisely the number of marks wrapping at that step. Hence S(k+1)-S(k)=r-e c_(e-1-k), so S(k)-S(0)=(rk mod e). This makes cut zero a minimum and forces equality by the mean computation. Conversely every equality case has this same remainder profile after putting a minimum at cut zero, and its successive differences recover the entire histogram. The multiplicities are floor(r/e) or ceil(r/e), distributed by the mechanical-word rule, rather than being arbitrary rounded counts.

For example r=4, e=8 gives largest possible best cost 12, attained by the four equally spaced residues {0,2,4,6}. For r=3, e=8 the sharp cost is 7, attained by residues {0,3,5}. These are stable lattices in the stated tame model by using the adapted base directions of the flag construction. In the [cyclic cut comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/851d9489a1ce7ba6edbbfea2220c96c8549967b1/research/euler-tame-stable-lattice-projective-cut-optimization.md), largest-exponent optimization can choose another cut for a general histogram; the extremal theorem here is for determinant cost only. No wild or cross-prime gluing follows.
