# One shared binary register for arbitrary verifier generators

The [binary single-generator banks](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) realize a list by joining separate verifiers. The [shared consecutive pair](https://github.com/eliottcassidy2000/math/blob/89d56b531e8b58ab51e98008c32e058e082c4a6d/research/singleton-verifier-binary-shared-face-exponential-transient.md) needs only one large normalizing chain. A bit-sliced correction lets **any** prescribed positive integers m_1,…,m_j share that chain and a single additional register. The probe count is additive in the number of generators and the number of bits of their range, not multiplicative.

Put q=min_i m_i, D=max_i(m_i−q), and let b(D)=0 if D=0 and 1+floor(log₂ D) otherwise. With at most
```
2[j + ceil(log₂ q) + b(D)]
```
repeatable probes and a linear number of failure supports, the exact levels are S=⟨m_1,…,m_j⟩ and, at **every** level k≥0,
```
B(k)=2k if k∈S; otherwise B(k)=2k+1.
```
In particular using q=1 as a base even if it is not a desired generator, and D=max_i m_i−1, gives size O(j+log(max_i m_i)). The estimate above with q=min usually saves when the generators are close.

## A shared normalizer and a shared difference register

Start with j free root slots u_1,…,u_j; write U=Σu_i. Use the binary subset chain for q, but replace the single initial slot of weight 1 by the entire set of root slots. Every use of that initial slot becomes a sum over all j, so the weight in the base register (roots included) is qU after ceil(log₂ q) additional slots.

Write d_i=m_i−q in binary. In descending bit order j'=b(D)−1,…,0, append one new correction slot: it is the sum of *all earlier correction slots* and the root slots u_i with bit j' of d_i equal to one. The sets of parents are disjoint and named. If C was the total of earlier correction slots, the new total is 2C+Σ_(i: bit j' is 1)u_i. Horner evaluation gives total Σ_i d_i u_i. The new slots never appear in a base equation. The total on one shore is therefore Σ_i m_i u_i.

Duplicate the actual slots into X and Y. As in the [complementary-exchange compiler](https://github.com/eliottcassidy2000/math/blob/351b967bf0211c49dd5de6bf80758a365986ea61/research/singleton-verifier-shared-dyadic-clock.md), use Y, each copy exchange Y−{y_i}+{x_i}, and each parent exchange Y−{y_i}+{x_p : p a named parent of i}, always with their complements. At total cost 2k the equations and copy relations are forced. The named free roots are nonnegative integers and recover every multiplicity uniquely. Thus the integral representations of k in the prescribed generators are in bijection with exact covers, not just a projection onto the same set of integer levels.

## The positive defect also survives sharing

The [one-root slack proof](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) works with any number of free roots. Choose just one root r and set x_r=1,y_r=0; give every other root weight zero in both shores. Begin with zero weights on all other slots and keep x_i=y_i on those slots. A parent exchange is feasible at cost 2k+1 when its parent sum minus y_i is zero or one. Initially this holds since only one root is active and no slot appears twice in a parent set. Increment the last slack nonroot slot in both shores. Its difference goes from one to zero and every affected later child goes from zero to one; all constraints remain feasible. When no slack is left the DAG has evaluated the coefficient vector of u_r, with X total m_r and Y total m_r−1. Since the Y total increased by one each time, every remainder 0≤k<m_r has a cover costing 2k+1. Translate by exact covers of level m_r. This proves the full defect formula with the **shared** support list, without any Cartesian product of rivals.

For generators 293,294,295,296,297 this uses 34 probes: five root slots, nine base slots, three correction slots per shore. The conductor is 21,389: for general consecutive generators q,…,q+d, 1≤d<q, the least level in residue s mod q is q·ceil(s/d)+s, 0≤s<q, because one needs at least ceil(s/d) choices to assemble an increment s and any larger representative increment s+qℓ needs at least as many. Thus the last gap is q·ceil((q−1)/d)−1. The bit compiler’s coefficients were checked on 34,440 triples of generators. The [single unpaired interval register](https://github.com/eliottcassidy2000/math/blob/7a5be640d8b381bbcfb24efc8ef1f0d2489f377d/research/hardy-singleton-binary-register-interval-exact-levels.md) is preferable when only a very long interval of generators is wanted; the shared bit register handles **arbitrary sparse lists**, gives named representation multiplicities, and retains the exact off-lattice cost. All probes here are repeatable singleton tests, not cyclic Rule 30 offsets.
