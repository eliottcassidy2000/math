# Exact negative-rung multiplicities in the omission density ladder

Use [the six-resonance table](https://github.com/eliottcassidy2000/math/blob/014d8ec982dc8c94af1dd5a0542275757fc10aac/research/hadamard-erdos-spread-rational-detuning-six-resonances.md) and count **distinct unequal aspect ratios up to swapping shores** that realize the density 1/2−1/(6n), n≥2. Define A(n)=2^(ω(n)−1) for n≥2, and A(1)=0. The answer is
```
A(n)                                         if n is odd,
A(n) + 2 A(n/2) − 1[n=4]          if n is even.
```
The square aspect ratio adds one to the count at n=4 only, from its additive detuning-two density 11/24. At even rungs a second copy of the coprime-factor count arises from the marked sum of the two axes.

Proof. Identify an unequal reduced slope with an unordered coprime pair {a,b}, 1≤a<b. The first two negative rows of the table give denominators n=ab and n=2ab. Those sets of slopes are disjoint and contribute A(n) and A(n/2) (the latter only for even n). The other two rows give n=2a(a+b) or n=2b(a+b). Write N=n/2. Choose an unordered coprime factorization N=xy, x<y. Only the smaller factor can be the marked axis, since the second factor is the sum of both axes. This produces exactly one slope {x,y−x}. Conversely both marked choices arise this way. It gives A(N) slopes, not 2A(N): a given slope cannot use two different marked axes for the same N, and the smaller-factor orientation is forced. The sole equal-axis output occurs at N=2, from (x,y)=(1,2). Thus the count is
```
A(n) + 2A(n/2) − 1[n=4].
```
There is no overlap between these new slopes and product rows: for the same slope n=2a(a+b)>2ab and n=2b(a+b)>2ab. This proves the formula. The unique square-aspect extra at n=4 restores one to the all-slope count. All limits are for the shared omission host.
