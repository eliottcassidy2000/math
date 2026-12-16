# A positive noncrossing Collatz orbit must build logarithmic drift

The [bounded-strip obstruction](https://github.com/eliottcassidy2000/math/blob/879180792ab66870f141cb40ff537ea045121731/research/collatz-narrow-boundary-strip-exact-entropy.md) rules out bounded nonnegative symbolic drift for a positive integer. The same counting mechanism in logarithmic windows yields a quantitative improvement.

Use the positive shortcut. For a hypothetical positive integer seed n with no contracting coefficient prefix, define
```
a_j = number of odd steps before time j
S_j = a_j log₂(3) − j >= 0
M_N = max_{0≤j≤N} S_j.
```
Then
```
liminf (M_N / log₂ N) >= c_* = 0.035856760034... ,
```
where c_* is the unique root of (1+c) H₂((log₃2)/(1+c))=1 in (0, 2log₃2−1). Here H₂ is binary entropy. In particular a positive survivor cannot merely oscillate in any sublogarithmically growing strip, even one whose cap tends to infinity.

## Proof

There are no repetitions in the hypothetical orbit. A repeated positive vertex would give an eventually periodic orbit; its periodic affine word has positive carry if it has an odd step, hence slope strictly less than one at a positive fixed value. A cycle with no odd step would also have slope strictly less than one and cannot fix a positive value. In either case a periodic tail would eventually make S_j negative.

The usual carry formula gives, for 0≤j≤N,
```
T^j(n) = 2^S_j [ n + (1/3) sum_(i<j, odd step i) 2^(-S_i) ]
       <= (n+N/3) 2^M_N.
```
Suppose for infinitely many large N that M_N≤c log₂ N with c<c_*. Take L=ceil(log₂(1+(n+N/3)2^M_N)). Each residue modulo 2^L contains at most one positive value in the resulting orbit height range, and the L-step parity word bijects with these residues. At each time j=0,...,N−L the next L-step word has at least α(L−M_N) odd steps, where α=log₃2: simply subtract S_j from S_(j+L). The N−L+1 distinct points are therefore contained in a binomial tail of at most
```
2^[ L H₂( α(1−M_N/L) ) ]
```
residues, using the standard entropy bound above half weight. For clarity put t=M_N/log₂ N. Then L=(1+t)log₂N+O(1) uniformly under the assumed cap, and the lower odd fraction is α/(1+t)+O(1/log N)>1/2. The exponent in base N is at most
```
(1+t)H₂(α/(1+t))+o(1) <= (1+c)H₂(α/(1+c))+o(1) < 1.
```
The middle function is increasing because its derivative is −log₂(1−α/(1+t))>0. This contradicts N−O(log N) distinct points. At c=0 the function is H₂(α)<1, and at c=2α−1 it is 2α>1, proving existence and uniqueness of the stated root. Numerical bisection gives the decimal; the inequality is in terms of the exact root.

The [exact boundary-circle test](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md) retains the direction of a marked escape. This theorem gives a necessary rate for its **noncrossing parity model**, not a rate for arbitrary escaping orbits: any initial contracting coefficient prefix would invalidate the nonnegative-drift assumption. The [first-crossing carry bound](https://github.com/eliottcassidy2000/math/blob/e2464ff27529e324c33833ce7a868d0325b49ca7/research/collatz-first-coefficient-crossing-sharp-carry-envelope.md) addresses the complementary finite-crossing case. Neither eliminates the possibility of a positive orbit with continuously available positive drift.
