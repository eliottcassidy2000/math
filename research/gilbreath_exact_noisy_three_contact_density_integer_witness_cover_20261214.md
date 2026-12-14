# Exact noisy three-contact screening for every binary stencil

[Kaczynski's clean finite-state cover](https://github.com/eliottcassidy2000/math/commit/08d2e491bcc57f3a86841ab5cc11308f26a85010) closes detection with two or three contacts for an arbitrary binary stencil. [Fermat's integer motif cover](https://github.com/eliottcassidy2000/math/commit/57ac1e5f1f25e8ebee56741b8604ddb541e20ed9) closes the noisy **two**-contact coefficient. The same sharp fixed/adaptive reduction works for **three** contacts, including stencils with compact three-contact witnesses that are not repeats of the two-contact motif.

Let P be a fixed nonconstant binary polynomial with P(0)=1. A tape y of length n has contact polynomial Py mod z^n. Use raw bits and pair XORs, with at most s false replies and e visible erasures, these bounds fixed. For b=2 or 3 and positive integer L let A_(b,L)(N) be the minimum total of integer marks m_i>=0 on N raw positions such that each nonzero f supported there with **untruncated** wt(Pf)<=b has sum_(i in supp(f)) m_i>=L. Then a finite automaton computes a rational rho_(b,L) with A_(b,L)(N)=rho_(b,L) N+O(1), and the exact leading read counts are
```
fixed b-contact detection:    (rho_(b,2s+e+1)/2) n + O(1)
adaptive b-contact detection: (rho_(b,s+1)/2) n + O(1).
```
Fixed recovery of at most **one** contact is exactly the b=2 fixed case, since its differences are the tapes with at most two contacts under this invertible triangular stencil. None of these statements gives a general recovery bound for two contacts or concerns prime-gap sparsity.

## Fixed and adaptive lower bounds

A fixed bank must have Hamming distance at least D=2s+e+1 from its zero output on every permitted nonzero input. Otherwise an adversary can erase up to e disagreements and split up to 2s remaining disagreements between the two explanations. For each compact witness count every queried endpoint as one local mark (a raw read counts once); a nonzero response needs at least one endpoint in the support. Thus at least A_(b,D)(n) endpoints are necessary, and each comparison pays for at most two. For the adaptive lower bound follow the all-zero branch with no erasures. A nonzero witness with at most s true positive answers on that branch could follow it by lying at precisely those answers. The same endpoint argument with L=s+1 therefore applies, independent of the erasure budget.

## Two guarded payloads implement the integer cover exactly

Split into two equal payloads, with deg(P) raw guard positions after each, and bounded leftover. Spend L repetitions of raw reads on guards and leftover, and compare corresponding payload positions with their multiplicities m_i from the integer cover. If a guard or leftover is truly nonzero, it supplies L positive reads. Otherwise the full two payload contact images are disjoint and untruncated (including the final guard). A nonzero image has weight at least two: a nonconstant P with P(0)=1 cannot divide a monomial. Hence at b<=3 only one payload can be active. Every paired read on that payload acts as a raw test, with no possibility of two-payload cancellation. The resulting clean bank has zero-distance at least L. It uses A_(b,L)(floor(n/2)-O_P(1))+O(1) reads. This is the marked two-rail XOR step, now with integer multiplicity instead of a Boolean pin.

For fixed detection take L=D. For adaptive detection take L=s+1, retry any erased read, and audit the positive initial answers by robustly rereading those comparisons. More than s observed positives already decide nonzero; otherwise there are at most s audits. A true nonzero tape cannot have all L positive clean comparisons hidden with only s lies. A true zero tape cannot pass a majority audit. The extra work is O_(s,e)(1), proving the formula.

## The finite integer cover

Clamp every multiplicity to L. As one scans the chosen mark sequence, take the set of all possible witness histories. Each underlying history retains the last deg(P) input bits, its accumulated contact weight at most b, whether a one occurred, and its accumulated weight sum of marks on ones, restricted to <L. Append each possible witness bit, compute the new contact bit, and discard overflowed histories. At the end append deg(P) forced zeros and accept exactly when no bad nonzero history survives. A transition's cost is the chosen mark. The resulting subset automaton is finite; retain states reachable from the start and leading to acceptance. Its minimum directed cycle mean is rho_(b,L) by the same accepting-walk argument as the [clean cover](https://github.com/eliottcassidy2000/math/commit/08d2e491bcc57f3a86841ab5cc11308f26a85010), or [Karp's cycle-mean algorithm](https://www.sciencedirect.com/science/article/pii/0012365X78900110). A fixed entry and exit plus repetitions of a minimizing cycle give the upper approximation at all n after at most a bounded number of all-L padding marks. Padding preserves the cover: any witness touching a padding site is already covered. Deleting cycles gives the matching lower approximation. For b=2 this specializes to the inverse-motif integer multicover. The b=3 automaton retains new supports rather than replacing them by a repeated motif.

## An explicit three-contact answer for a non-Pascal stencil

Take Phi=1+z+z^2 and P=Phi^3. In the [clean proof](https://github.com/eliottcassidy2000/math/commit/08d2e491bcc57f3a86841ab5cc11308f26a85010), every compact two- or three-contact witness contains a consecutive triple of raw ones, and f=Phi gives exactly such a triple with three contacts. For completeness: a three-term contact polynomial, after stripping its monomial shift, has its two positive exponents divisible by four, since evaluating it and its derivative at a primitive cube root forces both even and the square root repeats that argument. Its quotient by Phi^3 is then Phi times a polynomial in z^4. The two-contact inverse motif Phi(1+z^4) likewise consists of consecutive triples. Thus requiring total mark at least L on every consecutive triple is both necessary and sufficient, giving rho_(3,L)=L/3 exactly. A period-three mark pattern (L,0,0) attains the bound. In this stencil the exact noisy fixed and adaptive three-contact densities are respectively (2s+e+1)/6 and (s+1)/6.

The difference from the two-contact motif calculation is visible already in the clean case rho_(2,1)=1/5 versus rho_(3,1)=1/3. The protected payloads spend the sharper of these two budgets without assuming any arithmetic origin for the contacts.

## A non-tiling stencil with an exact one-erasure cost

The parallel [low-contact noisy multicover](https://github.com/eliottcassidy2000/abstract-structures/commit/e4f71ae1998fafbf5f3071807e8725d9df033f37) also gives this general reduction. For a genuinely non-tiling inverse, take P=1+z+z^2+z^4, T=7 and B=1+z+z^3. At b=2 the following values are exact:
```
rho_(2,1)=2/5,   rho_(2,2)=3/4,   rho_(2,3)=1.
```
The first is the [known gap argument](https://github.com/eliottcassidy2000/math/commit/c54a7599). The third follows from summing constraints over all shifts and from putting one mark everywhere. For two-touch coverage the period 0111 attains 3/4, and the finite potential below proves the lower bound on every cycle. Store the last three marks (a,b,c) in base three. Appending w is legal iff a+b+w>=2. Its adjusted edge cost is 4w-3. Adding the potential difference at the two states makes every adjusted edge cost nonnegative, so summing around a cycle proves the claimed mean.
```js
const h=[-9,-7,-4,-5,-3,-2,-3,0,0,-8,-4,0,-5,-2,0,-3,-1,0,-6,-2,0,-4,0,0,-3,0,0];
for(let i=0;i<27;i++)for(let w=0;w<3;w++){
  if(Math.floor(i/9)+Math.floor(i/3)%3+w<2)continue;
  const j=(i%9)*3+w;
  if(4*w-3+h[i]-h[j]<0)throw Error([i,w,j]);
}
```
Hence for fixed recovery of one contact, one visible erasure and no lies costs **3n/8+O(1)**, while one lie and no erasures costs **n/2+O(1)**. Repeating the clean bank would cost 2n/5 or 3n/5 respectively. Adaptive detection with one lie costs 3n/8+O(1) at the same stencil and two-contact detection budget; this is different from adaptive single-contact recovery. More generally rho_(2,L)=L/3 for this motif if and only if 3 divides L. Equality forces every translate on an optimal period to have total exactly L, so the centered periodic sequence obeys the homogeneous recurrence with characteristic values among roots of 1+z+z^3 on the unit circle. There are none: three unit summands summing to zero would force z and z^3 to be the two primitive cube roots, but z being such a root would make z^3=1. The only periodic equality pattern is consequently the constant L/3.
