# The short-arc ceiling is governed by gcd(N,k−1)

Let N calibrated anchors lie on a circle of circumference 2a, with k≥2 required agreements and l=k−1. Use the [exact noise scale](./tournament-clock-calibrated-noise-extra-references.md)
```
g_k=min(L_k/2,D_l),   g_k≤a l/N,
```
where L_k is the shortest k-anchor arc and D_l is the least, over anchors u, of the l-th closest *other* anchor to the antipode of u. The complete criterion for this upper ceiling is:

- **N and k of opposite parity:** attained.
- **N and k of the same parity and gcd(N,l)>1:** the supremum is a l/N, but no distinct layout attains it.
- **N and k of the same parity and gcd(N,l)=1:** even the supremum is strictly smaller than a l/N.

The second item extends [Shannon and Weil's repeated-triple family](./dark-circle-six-anchors-four-agreements-exact.md) from l dividing N with an even number of periods to arbitrary gcd>1.

## Proof on the quotient circle

Put g=gcd(N,l), n=N/g, s=l/g, and L=2a/n. If the short-arc ceiling is attained, all l-gap spans must equal sL by averaging. Consecutive differences then force the ordered gaps to be g-periodic. This also holds for a limiting layout permitting coincident anchors, because the same gap sums are continuous. Thus the layout consists of n copies of a g-mark pattern on a circle of length L.

Consider the open arc of radius sL/2 centered at the physical antipode of a mark. Its length is exactly s periods. Since l<N, it cannot contain the starting mark, including in the limit. If no projected mark lies at an endpoint of this arc, it contains exactly sg=l marks, counting multiplicity. If a projected mark lies at an endpoint, both endpoints project to that same site; every mark at that phase is excluded from the count, which is then at most l−1. Thus D_l≥sL/2 is equivalent to requiring every projected mark to have some projected mark at its arc endpoint phase. That phase is translated by (n−s)L/2 from the mark.

If n,s have the same parity they are both odd (coprime), the phase is unchanged, and every periodically repeating layout attains the ceiling. If their parities differ, the endpoint phase is the quotient antipode. A distinct projected pattern can meet this condition exactly iff g is even. These two possibilities give precisely opposite parity of N and k. They also classify the distinct maximizing layouts: g-periodic gaps, and in the differing-(n,s)-parity case an antipodally closed projected pattern.

For same parity of N,k, the integers N,l have opposite parity; g is odd and n,s differ in parity. When g>1, pick a quotient multiset supported at two antipodal sites, with positive multiplicity at both and total g. Repeating it gives the exact ceiling in the space allowing coincident marks. Split each cluster into distinct nearby sites and repeat that perturbed period; L_k remains sL, and D_l tends to sL/2 by continuity. Thus distinct layouts approach, but cannot attain, the ceiling. When g=1, no quotient multiset meeting the antipodal condition exists even with coincidences. The compact simplex of ordered gap lengths and continuity of the two objective terms now give a strictly smaller supremum. The claimed strict gap is qualitative; its exact size is not computed here.

For example N=15,k=7 has gcd(15,6)=3. The limiting six-gap ceiling is 2a/5 and can be approached by a repeating three-mark pattern, even though six does not divide fifteen.
