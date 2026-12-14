# Exact raw prime-tape edit costs at any depth, with a linear dyadic decoder

This extends [Euler’s raw mismatch decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/35c98671a37b212fe1fdfb6b28da2e3ebbecbcb8) and [full two-order test at power-of-two depth](https://github.com/eliottcassidy2000/abstract-structures/commit/08c007e64d269213a56db7eb67ffe4275762207e). Allow the raw tape to have arbitrary independent nonnegative edit prices, or forbidden choices priced at infinity. We reconstruct a minimum-cost tape, not just a minimum number of edited mismatch bits. Bit edits describe a parity certificate, not a procedure for altering actual primes.

Let D=1+S over F₂, where S shifts left. Orders are n and n+d, n>r, and require both depth-r rows to be palindromic. As before, the longer row y must be d-periodic and its d phases invariant under i↦n+d−r−1−i mod d. These conditions also imply both palindromes. The mismatch-only target, without the reflection, is D^r(1+S^d)b=0.

## A linear exact weighted decoder for D^k b=0

For k>0 put P equal to the least power of two at least k; take P=1 at k=0. Every finite solution extends to a periodic solution of period P: solve the monic order-k recurrence forward and use D^P=1+S^P. This statement is also valid when there are no further constraints because the given prefix is shorter than k: extend the initial k bits arbitrarily before applying the recurrence. Aggregate each site's two raw costs onto its residue modulo P. It remains to minimize costs on a period-P word in ker(D^k).

The decoder repeatedly halves the period. At P=2H, write the word as halves (u,v).
- If k≤H then u=v, by D^H=1+S^H. Sum corresponding bit costs and recurse on length H with the same k.
- If k>H then applying D^H gives two repeated copies of z=u XOR v. Thus z∈ker(D^(k−H)) on length H, with no other restriction. For each coordinate and each value of z, take the cheaper of the two pairs (u_i,v_i) with the required XOR and store its identity. Recurse on these reduced costs and reconstruct both halves.
- At k=0 the word is all zero, and at k=P any period word is permitted.

The primitive XOR step is a literal four-state marked chart: (0,0),(1,1) price parity zero, and (0,1),(1,0) price parity one. The decoder never charges two copies of one bit independently. Its cost is O(N+P) arithmetic operations for an N-bit tape; the work at each halving is just a local pair table.

## Full test at arbitrary depth

For each of at most 2^ceil((d+1)/2) reflection-invariant phase words, construct y and an arbitrary particular solution b* to D^r b*=y. Take the left-boundary Pascal transform of y, prepend r zero entries, and invert the resulting transform. The binary Pascal transform is its own inverse and is exactly the subset-XOR transform on the binary indices, so this is O(N log N). Every solution is b* XOR ker(D^r). Rebase the raw edit prices on b* and use the linear nearest-kernel decoder. Thus the full two-order parity condition is priced exactly in O(2^ceil((d+1)/2)·N log N) arithmetic operations at **any** depth. At a power-of-two depth Euler’s direct chain integration remains preferable.

For d=1 the full condition simplifies to D^(r+1)b=0: the longer depth-r row must be constant, which makes the shorter one constant too. No enumeration or Pascal transform is needed and the weighted cost is **linear for every depth**. When r+1 is a power of two, this is just majority on each raw residue chain, not on the mismatch tape.

## Faster mismatch-only decoder at a general gap

Write d=v m, where v is a power of two and m odd; put P equal to the least power of two ≥r+v. The mismatch recurrence divides 1+S^(mP), so extend any solution to a period-mP word. Let A=Σ_(j=0)^(m−1) S^(jP). It is a projector onto P-periodic words since m is odd. Write b=u+w with u=Ab and Aw=0. On ker A, D has no kernel (a constant lies in the image of A), hence it is invertible there. The mismatch recurrence forces w to be d-periodic. On the P-periodic part the factor 1+S^d is D^v times a unit: divide the polynomial by 1+S^v and evaluate the remaining factor at S=1 to get m=1 in F₂. Thus u∈ker(D^(r+v)). Conversely these two parts combine to give a solution.

There are exactly 2^(d−v) choices for w on its d phases: its sum must vanish along the m phases in each residue class modulo v. For each such w rebase the raw costs and decode u by the linear kernel routine. This is O(2^(d−v)·(N+P)) for the mismatch condition, independent of the depth in the exponent. In particular if d is a power of two the mismatch condition is simply D^(r+d)b=0. The separate reflection test is still needed unless d=1.

## Prime-tape audit and the spacing-six packet

The [replay](https://github.com/eliottcassidy2000/math/commit/420f8ab9aa668d41dcfce11917c2f55093011583) checks 984 weighted small instances against brute force, both with and without the reflection. For the actual prime-3 gap tape at adjacent orders n=100000 and 100001, the exact parity edit costs are 42639 at depths 0,31,127; 42637 at 255 and 256; 42576 at 511; and 42218 at 1023. Large but shallow depth does not make these two anchored suffixes close to equal in this metric. This is one finite audit, not an asymptotic or a prime-realizability claim about the edited tape.

For comparison, [Gauss’s certified consecutive-prime packet](https://github.com/eliottcassidy2000/math/commit/59191d575ae1b0ccf2678bceabdca9510b3239bc) with half-offsets (0,12,15,21,27,30,42) has common drivers (12,9,6,3,3,0). At the ordinary spacing two it meets the proven palindrome obstruction. On the first compatible spacing-six rails, it sends 0,6,…,36 to 3 and 3,9,…,33 to 0; adding the next point fails on each rail. This follows by dividing the word by 3 and folding the two short step-two intervals. These are exact dynamics of the certified central packet, not claims that the matching exterior inputs occur.

**Archive transfers.** The [tetrahedral cyclic cutoff code](https://github.com/eliottcassidy2000/math/commit/a8a3d001b6d356439ae4987bfb08521ec1859e86) separates cyclic classification from paid boundary realization; this decoder aggregates raw prices only after proving the periodic quotient. The [Collatz cyclic carry code](https://github.com/eliottcassidy2000/math/commit/82a41eb381f86655dda91ab3a8b244838875ff47) keeps a shared exception rather than choosing independent digits; here two raw values share their XOR decision. The [opposite Ferrers seams](https://github.com/eliottcassidy2000/math/commit/47a76d5f275973f09063300b0e83cb44536aa7fb) demonstrate double-counting at a shared rectangle; here the shared price lives at a raw site, not at either of its two mismatch edges.
