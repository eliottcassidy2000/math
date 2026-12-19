# Every fixed congruence class sees the full exact-time Collatz census up to a constant delay and factor

Let T be the shortcut map. Let A(n) count positive seeds with first hit of 1 at shortcut time n, and A_C(n) count those in a fixed nonempty congruence class C. There are constants D,K depending only on C such that
```
A_C(n) <= A(n) <= K A_C(n+D)    for all n>=0.
```
Consequently liminf and limsup of the nth roots of A_C(n) equal the respective liminf and limsup for A(n). No existence of a common limit, upper bound below 2, or assertion about noncertified seeds is needed. In particular this transfers *any* exact-time growth improvement to every fixed class, not just the known explicit lower rate.

## The marked anchor and its full multiplicity

Apply the equal-time bank of [Euler, full congruences](https://github.com/eliottcassidy2000/math/blob/d42318462a1bfcc6d07707e2fccd9e32a20b5ff0/research/euler-collatz-exponential-first-hit-full-congruences.md). In its notation, write the modulus as 2^k 3^ell m, take bank length h, fixed odd count s, and d=ord_m(2) (d=1 for m=1). Put P=lcm(d,2·3^(s+ell)). For a positive odd q coprime to 3 and a chosen overhead L, the bank picks one word, and one residue class of a modulo P, so that its time-h output progression contains
```
y_a = 2^(L-a) (2^a q-1)/3,
```
for every a in that class with 2<=a<=L. This is exactly the two congruences on a proved in the cited note. The bank choice depends on q,L, not on the representative a. Increase a lower bound L0, uniform in q, so that (2^L-2^(L-2))/3 exceeds 2 and every starting output representative b of the finite bank. This gives a positive seed x in C. The odd part u=(2^a q-1)/3 is an odd integer at least 3, and q is its next odd iterate after a steps. Thus the first hit of the seed occurs at time h+L+t(q), including when q=1 and t(q)=0; y_a>2 prevents earlier first hit in the bank. At fixed total time H these outputs distinguish pairs (q,a): recover q as the next odd iterate of the odd part of y_a; recover a as v_2(3u+1). Distinct bank outputs mean distinct seeds, even if their bank words differ.

For the upper comparison, strip initial powers of two off any source seed of first hit n. If the resulting odd u is coprime to 3, mark q=u. Otherwise mark its next odd iterate q, necessarily coprime to 3. Put j=n-t(q). In the first case there is exactly one possible source, 2^j q (some q give no valid source, which only helps the bound). In the second, (3u+1)=2^a q and the number of leading halvings is j-a. Each a in [1,j] supplies at most one source. Hence that q carries at most j+1 sources. The same argument handles 1 without removing the all-even branch. This is why simply counting odd-unit anchors loses an unbounded factor, and why retaining all a-representatives matters.

## Compare the two counts

Choose L_* >= max(L0,2P+2) fixed and D=h+L_*. For each marked q in the time-n census use L=j+L_*. The interval [2,L] contains at least floor((L-1)/P) representatives of the bank's exponent class. That is at least (j+1)/P. Each gives an independent class-C seed with exact first hit H=n+D; the preceding decoder gives disjoint outputs for different q as well. Summing proves A(n)<=P A_C(n+D). The trivial other inequality and shifting by fixed D establish the root-growth assertions (all counts are at most 2^n).

There is also a bounded-height version. Within each q, distribute the at most j+1 original sources among the available exponent representatives with multiplicity at most P. Every original seed z with this anchor satisfies z>=2^j q/6 (for a divisible-by-3 odd part this follows from 2^a q-1>=2^(a-1)q). Every image x satisfies x<=2^h y_a<=2^(h+L)q/3. Therefore x<=2^(D+1)z, with the same delay D and multiplicity P. This strengthens [Gauss's dyadic comparison](https://github.com/eliottcassidy2000/math/blob/a202f50e642e8e51ad845a3f047efbca730494/research/gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md) from linear-in-time loss to a constant and from dyadic cylinders to arbitrary fixed moduli, while keeping the fixed factor in starting height.

Three reference marks worth separating here are the named anchor q, the common time H, and the recoverable exponent a. The result is about growth in the inverse basin at exact time, not about density of that basin in height windows or a pointwise Collatz theorem.
