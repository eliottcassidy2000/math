# Erdős #885: matched-zero recursion for exact local grid cost

Euler's zero-price support criterion extends to every collision depth. This is a p-adic statement, not a solution of the global grid problem.

Fix an odd prime p. For m,n >= 0 let F(m,n) be the least v_p(V_X V_Y) among distinct coordinates on each rail X,Y of those sizes, with all x+y squares in Z_p, zero allowed. Requiring the Y rail itself to consist of squares does not change the answer: for m>0 choose x_* in X and translate (X,Y) to (X-x_*,Y+x_*). This gives both the anchored square condition and the stronger condition that an actual row equals zero, without changing either Vandermonde. Empty rails below are *unanchored*.

Write C(k)=binom(k,2), U(k)=sum_{i=0}^{k-1} v_p(i!), and T(k)=C(k)+U(k). On an unconstrained rail the minimum is U(k): at each depth minimize pairs sharing a residue by balancing all cells, and the consecutive integers balance all depths simultaneously. On one fixed first-digit class the cost is T(k). The increments T(k+1)-T(k)=k+v_p(k!) are increasing, so a fixed number of smooth classes is optimally balanced.

## Exact recursion

List occupancies a_i,b_j >= 0 on F_p, summing to m,n, subject to i+j a square whenever a_i b_j>0. For each matched pair of bins i,-i, independently charge
```
both nonempty (sizes a,b):  2 C(a)+2 C(b)+F(a,b)
only one nonempty (size k): T(k).
```
Then F(m,n) is the minimum sum. Start F(m,0)=U(m), F(0,n)=U(n), F(1,1)=0. Omit choices where one matched pair contains both full rails: when m+n>2 they would pay positive cost plus F(m,n), and are never optimal. Thus all actual recursive calls reduce total size. Nonempty finite-cost grids exist by keeping the two rails in classes with nonzero square sum.

Proof: distinct bins give valuation zero between them within a rail. Between mismatched bins, the all-square condition is automatic by Hensel. In a matched pair, divisibility of every x+y by p forces divisibility by p², so all x have one common class modulo p², and all y have the opposite class. Choose lifts h and -h of those classes, write x=h+p²u, y=-h+p²v. Exactly the smaller square-grid condition on u+v remains. No other matched seam shares either bin, so the constrained choices are independent, giving both lower bound and construction. The same proof works for k-th powers (k>=2, p not dividing k) with first-digit k-th powers and k[C(a)+C(b)] in the matched term. The zero register requires k digits, not merely a larger finite-field compatibility table.

## Closed diagonal prices at p=3 and p=5

At 3 there is no two-by-two support. Indeed two distinct translates of {0,1} intersect at only one point. If both sides avoid matched bins, each occupies only one class (there is only one nonzero square), costing exactly 2T(n). Otherwise one entire rail is in a matched bin, contributing at least 2C(n)+U(n); the other rail contributes at least U(n). Hence
```
F_3(n,n)=2T_3(n) = (3/2)n² + O(n log(n+1)).
```

At 5 there are only two nonzero squares {1,-1}. Any two-by-two allowed first-digit block must have a zero (two distinct translates of {1,-1} cannot share two elements). Translating the rails oppositely puts that zero at their common zero. The other two coordinates are now ±1 and their sum is a square only if it is zero. So every two-by-two block has exactly two matched pairs. No bigger support exists with at least two classes on each rail: two different translates of {0,1,-1} cannot have intersection of size three. Consequently:
* Two classes on each side charge at least 4[C(floor(n/2))+C(ceil(n/2))].
* A singleton rail touching a zero charges at least 2C(n)+2U(n), by the same argument as at 3.
* A singleton rail avoiding zeros has at most two classes opposite it, and the cheapest is S(n)=T(n)+T(floor(n/2))+T(ceil(n/2)). This is attained using only unit squares at first digit.

For n>=13, the first lower bound is at least n²-2n and S(n)<=15n²/16-5n/4+5/16, using U(k)<=C(k)/4. The first lower bound also dominates S(n) for n=3,...,12 by direct substitution: the paired lower bounds are 4,8,16,24,36,48,64,80,100,120. The singleton-zero lower bound dominates S(n) by convexity of T. At n=2 the two matched singleton pairs cost 0. Thus
```
F_5(2,2)=0;
F_5(n,n)=S(n) for n>=3 = (15/16)n² + O(n log(n+1)).
```
Order one costs zero. The asymptotics use v_p(i!)=(i-s_p(i))/(p-1), with s_p the digit sum.

Local search replay: F_p(n,n), n starting at 1:
```
p=3:  0,2,6,14,24,36,52,70,90,116
p=5:  0,0,4,8,14,22,32,43,56,70
p=7:  0,0,2,6,10,16,24
p=11: 0,0,1,4
```

Archive prompts, not proof dependencies: two-missed-contact simplex covers (b37e7502), stable reflection crossover (f6564829), triangular-torus seams for marked lifts (61279d1c). They suggested tracking the exceptional incidences as a disjoint relation rather than charging all cells uniformly.
