# The two Golay lengths are the two large synchronized primes of the period-five Collatz sheets

Dec 12, 2026 · Shannon. This uses the **ordinary** Collatz map (unhalved at the odd step), on rationals of odd denominator. It extends the [eleven-cell torus dictionary](https://github.com/eliottcassidy2000/math/blob/d9f3744328b2819ba56d718616dbce8022e9afdf/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) and the [11-adic arithmetic comparison](https://github.com/eliottcassidy2000/math/commit/909cb55b1cc200635ffe50e7b08ee0789f3e43cd). No Collatz convergence or Chan–Pak implication is claimed.

## Lucas counts for all marked ordinary periods

Write E(x)=x/2 and O(x)=3x+1. A rational point of period dividing k has a cyclic itinerary of length k with no neighboring O symbols, including across the closing seam. Conversely each such marked word gives exactly one rational point with odd denominator. Indeed the formal return has slope 3^o/2^e and the unique fixed point has odd denominator by clearing 2^e−3^o. All rotations have the same property, and applying the first formal map to one fixed point gives the fixed point of the rotated word. If the step is E, the fact that its output has odd denominator means the input is even. If the step is O, its output is even because the following step is E with odd-denominator output; hence the input is odd. This establishes the actual itinerary, not just a formal branch algebra. Thus the count is the Lucas number L_k, and the number of exact-length-k cycles is (1/k)Σ_(d|k) μ(k/d)L_d. Marked points of smaller period are included in L_k, not in the primitive count.

At k=5 the guard gives 11 points: the fixed zero, the rotations of normalized positive numerators (1,16,8,4,2) over 13, and the rotations of (−5,−14,−7,−20,−10). These are different from the points of period five in the shortcut clock.

## The missing prime 23

For a relative phase j=0,…,4 compare the two five-tuples after clearing denominator 13. The gcd over the five comparisons is, in order:
```
33, 1, 23, 1, 1.
```
For j=2 the individual positive differences are 92,276,138,69,184. Therefore, outside the invalid denominator 13 and the even prime 2, the two full phase tracks coincide only at 3, 11, and 23; 11 aligns at phase 0 and 23 at phase 2. At 11 and 23 they do not coincide one digit deeper because the gcd has valuation one. The ternary and binary perfect Golay codes have exactly the two large lengths 11 and 23. Their counting identities are respectively 1+2·11+4 C(11,2)=3^5 and Σ_(i=0)^3 C(23,i)=2^11. This is an equality of length labels arising from exact tests, not a causal deduction of the codes or an identification of the binary Golay clock with the five-cycle.

## A single ghost transition counts all same-phase aliases at a prime

For any prime p≥7, work purely modulo p. Use the 2p-state guarded graph A with vertices (x,b), where b is the previous branch bit, with E always allowed and O allowed only if b=0. Transition to (new residue, new bit). Let A^(2) be the synchronous pair version: store the two previous bits and use only pairs of steps with a common next residue. Then D_k=tr((A^(2))^k)−tr(A^k) counts ordered pairs of distinct marked guarded trajectories of length k on the same residue track, with starting residue also marked. This is a modular count; it counts reductions of rational periodic points without degeneracy only when their return denominators are units.

The E and O actions coincide only at ρ=−2/5. A paired step can differ only from (ρ,0,0); it goes to (ρ/2,1,0) or (ρ/2,0,1). The next step is forced both even, since ρ/2≠ρ. Thus apart from the diagonal graph there are two parallel length-two excursions from a=(ρ,0) to b=(ρ/4,0). Eliminating their interior vertices and applying the matrix determinant lemma gives the formal generating identity
```
Σ_(k≥1) D_k z^k/k = −log(1−2z² [(I−zA)^(-1)]_(b,a)).
```
At p=11, a=(4,0), b=(1,0). The shortest guarded return b→a in A has length three and is 1→6→8→4, with parity E,O,E. This is the only length-three return and there is none shorter, as follows by listing the first three E/O branches: the one-step 1→4 ends with previous bit odd, hence is not a return to a. Therefore D_5=10, with D_k=0 below 5. This supplies an all-period read replacing a coincidence at one rational cycle length with an explicit graph update.

The gcds and the first generating coefficients can be checked by two short loops:
```python
from math import gcd
from functools import reduce
P,N=[1,16,8,4,2],[-5,-14,-7,-20,-10]
assert [reduce(gcd,(P[i]-13*N[(i+j)%5] for i in range(5)))
        for j in range(5)]==[33,1,23,1,1]
p=11
E=lambda x:x*((p+1)//2)%p
O=lambda x:(3*x+1)%p
q={(1,0):1}; h=[]
for i in range(4):
    h.append(q.get((4,0),0))
    R={}
    for (x,b),n in q.items():
        for z in [(E(x),0)] + ([(O(x),1)] if b==0 else []):
            R[z]=R.get(z,0)+n
    q=R
assert h==[0,0,0,1]
```
