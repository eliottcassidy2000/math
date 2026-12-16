# One slope-one modulus counts ternary Collatz breaks across unequal macro lengths

This follows the [single growing aggregate](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md), but the three symbols here carry 0,2,4 actual breaks, their affine carries are in **exact arithmetic progression**, and the macro lengths may differ. The read is at a completed macro boundary with a starting residue supplied. This is a finite path and readout result, not an orbit frequency or descent result.

Take odd-hop cores
```
A=(3,1,1,1,5), B=(2,2,3,3,1), C=(4,2,2,2,1).
```
The total depth is 11 in each five-hop core. In height coordinates their affine maps are (243 x+s c_i)/2048, where c_i=601,1741,2881 for i=0,1,2 on sign s=±1. These values follow from c=sum_j 3^(4-j) 2^(sum_{l<j} a_l), and satisfy c_i=601+1140i. Exactly 2i depth values are even, so 2i is the number of broken gaps. Since v_3(1140)=1, these also give an alternate three-choice alphabet with one active trit as in the [guarded decoder](https://github.com/eliottcassidy2000/math/blob/70f6bcd4a2cf50e0636f1103d289780e5c6c70bd/research/collatz-three-choice-guarded-core-one-active-trit.md).

Put q=243/2048. Choose a positive integer ell coprime to 95 and define
```
Q = (2048^ell − 243^ell)/1805,   1805 = 2048−243 = 5·19².
```
This Q is odd, prime to 3 and a unit with respect to 1140: neither 5 nor 19 divides Q, since for p=5,19 the sum defining Q reduces modulo p to ell·243^(ell−1) and ell is prime to p. Thus the difference delta=s·1140/2048 is a unit modulo Q, and q^ell=1 modulo Q. In table labels m=4x+s the difference is simply 4delta, also a unit.

A macro of **any positive length h·ell cores** consists of the chosen symbol in its first core followed by h·ell−1 copies of A. Over Q its baseline (all A) is exactly the identity, not merely a map with unit slope: the sum 1+q+...+q^(ell−1)=Q/2048^(ell−1) vanishes. The chosen first symbol leaves only the translation i·delta·q^(ell−1), independent of h. Any sequence of such macros therefore has endpoint difference equal to this known unit times the sum of its symbol indices modulo Q. Take Q greater than twice the number of macros, so the single residue determines the exact sum and hence the exact total number of broken gaps, **with no need to know the individual macro lengths**. Choosing ell=O(log H) is sufficient for H macro choices, so the residue has O(log H) bits. An incomplete last macro need not satisfy the same rule.

Every finite macro schedule is an actual finite parity itinerary by the dyadic cylinder rule, with a prescribed independent starting residue modulo Q by CRT. If desired, prepend a common all-unit-hop preparation chosen to offset the maximum negative bare log multiplier of the macro tail. Then the entire observed run stays above the bare multiplier-one barrier; choose the integer start large enough to absorb the affine corrections. Use the supplied starting receipt at the beginning of the macros. The preparation need not itself be slope-one modulo Q, and the statement does not claim small fixed guards for all macro lengths.

The construction counts weighted symbols but does not recover order: completed macros are translations in the same residue ring and commute. Capturing an order-sensitive statistic requires retaining an additional nontrivial slope or a different observation.
