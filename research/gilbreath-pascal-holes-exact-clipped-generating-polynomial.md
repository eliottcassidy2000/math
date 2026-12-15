# Count all allowable hole shapes with the physical clipping retained

The [first forbidden repeated words](https://github.com/eliottcassidy2000/math/blob/92be262dfa10b5ed2729759a1bc5dc2010b7dc7b/research/gilbreath-pascal-hole-first-forbidden-repeat-shapes.md) and the [actual collar hole limit](https://github.com/eliottcassidy2000/math/blob/3f7e3f8014945b62d763b84488023fa9c52d698b/research/gilbreath-terminal-collar-pascal-holes-and-quadratic-mass.md) give an exact weighted enumeration of all eligible hole sets, even where physical columns wrap modulo the Pascal period.

Let L>0 be the number of Pascal evaluations, Q the next dyadic width, and w_u the number (or total weight) of eligible physical positions congruent to u modulo Q. Put I_(Q,L)(z;w) equal to the generating polynomial of independent marked hole sets, counting physical choices and marking the number chosen by z. Such a set cannot use one residue twice. If L=Q the polynomial is simply ∏_(u<Q)(1+w_u z); if L=0 it is 1.

Otherwise set m=Q−L, B the next dyadic width for m, and d=Q/B. For each v<B the fiber G_v={v+jB : 0≤j<d} is one full repetition group. Define
```
F_v = z^d · product_(u∈G_v) w_u,
P_v = product_(u∈G_v)(1+w_u z) − F_v.
```
The first is the weight of occupying the whole group, the second of a proper selection. Then the exact recursion is
```
I_(Q,L)(z;w)
 = Σ_(S independent for width B−m on B residues)
       product_(v∈S) F_v · product_(v not in S) P_v.
```
Indeed a dependency on the original holes must copy its short support into every block, hence it is supported on the union of full repetition groups. The allowable full group addresses must themselves avoid the short dependency code; by substituting z=1+t in the short polynomial this is exactly independence for Pascal width B−m, including width zero. That condition is sufficient in the model, since any forbidden short word lifts by the repeated factor to an original forbidden support. The recursion shrinks the bank at each step; it glues an arbitrary proper occupation with the exact restriction on a full group. If the weights are formal one can use ∏P_v times the shorter independence polynomial evaluated at single-site weights F_v/P_v, with all denominators canceling. Direct partial selections avoid any division.

## Literal clipped example from the 4,096 collar

Take e=32 and last-black residue s≡1568 mod 4096, so n₀=1536, L=1537, Q=2048, and eligible high columns are the actual positions 1537,…,4063. Their weights are two for residues 1537,…,2015 and one otherwise. There are B=512 fibers of size four; 479 have weights (1,1,1,2), 33 have all weights one. Here B−m=1: every short Pascal row is the same singleton one, so at most one fiber may be wholly occupied.

Writing A(z)=1+4z+6z²+4z³ and B(z)=1+5z+9z²+7z³, the exact polynomial is
```
A^33 B^479 + 33 z^4 A^32 B^479 + 958 z^4 A^33 B^478.
```
Its maximum degree is 1537, and the top coefficient is 4063·4^32·7^478. Thus the maximum cardinality and the number of ways to reach it are controlled by the clipped register, not by a binomial choice of any 1537 columns. This enumerates admissible column-direction shapes, not the distribution of actual holes on prime tapes or a proof of Gilbreath.
