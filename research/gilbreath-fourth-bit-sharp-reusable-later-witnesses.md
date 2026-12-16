# Sharp number of later witnesses for the full mixed fourth-bit quotient

The [paired fourth-bit ledger](https://github.com/eliottcassidy2000/math/blob/c8a6274f14dfb93dd1f9ec5ed9a90a9dfd354fef/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md) and [all single-boundary-mark repair](https://github.com/eliottcassidy2000/math/blob/8045233a0c242ab81b2498073ce0dcf1bcceb687/research/gilbreath-all-boundary-signs-full-mixed-quotient.md) use different later witnesses as needed. Count instead the number of **distinct later gates** in a bank, leaving the earlier gates free to vary. At dyadic width P≥8, one later gate suffices for every single-boundary sign reference except the penultimate mark (P−2,0). That reference requires exactly two. The all-positive reference also requires exactly one. This is not a count of paired experiments: each earlier gate still needs its interaction read.

Put Y=1+z over F₂. An earlier gate (u,i) must be invisible, i.e. i&u≠0. Paired with an active later invisible gate (P−1−q,t), it supplies its mask z^iY^u iff j=i−t is a submask of P−1−q−u and u<P−1−q. Write v=u+q. Multiply every mask by Y^q/z to use a common polynomial coordinate. The resulting rows are precisely
$$
z^{j+t-1}Y^v,\quad q+1\le v\le P-2,\quad j\mathbin{\&}v=0,\quad (j+t)\mathbin{\&}(v-q)\ne0 ,
$$
where j≥0 and j+v≤P−1. The first bitwise condition is the bridge by Lucas, the second is the earlier gate's invisibility. A full set of distinct leading degrees in the transformed coordinate gives independent earlier masks (and therefore independent mixed responses).

## One fixed witness, except at the penultimate mark

Take q=2,t=1: h=(P−3,1). Its downstream binomial is 2, so it is active positively. The only later boundary mark that can switch it off is B=P−2: the boundary shift must exceed zero and contain the bit of t=1, and the only possibilities for that shift are 1 or 2. Hence h is available in every other reference.

Its allowable rows span every degree 3,…,P−1 in the triangular sense:
* At odd n≤P−3 use v=n,j=0.
* At even n not a power of two, let v be its largest power-of-two bit and j=n−v. Then j>0 is even, j<v; some bit of j is ≥1 and survives in (j+1)&(v−2).
* At a missing power of two n≥4 take the sum of rows (v,j)=(n+1,0),(n,1). The result is Y^n because Y+z=1. Both rows are allowed and both individual leading degrees are n+1 before cancellation.
* At n=P−1 take (v,j)=(P−3,2).

These P−3 linearly independent combinations give the whole even interior quotient. The number of later states is one, irrespective of the required rank.

## Two and only two at the penultimate mark

A single witness covering a mask containing source 1 must have t=1: the earlier horizontal index is necessarily 1 and an invisible witness has t≥1. One covering source P−2 must have t≥P−2−(later height), since the earlier gate reaches that source at its rightmost point and can decrease horizontal index only once per step. Both endpoints thus require a witness of height ≥P−3. At height P−3 the only invisible gate is (P−3,1), which is inactive for the penultimate mark; at greater heights no invisible gate exists. This proves the lower bound.

Use q=4 with t=1 and t=3, the two later gates (P−5,1),(P−5,3). Their downstream binomials are both 4. The penultimate mark activates both by the Lucas shift 3. In the common coordinate their rows span all leading degrees 5,…,P+1:
* At odd n≤P−3 use t=1,v=n,j=0. At n=P−1 use t=1,v=P−3,j=2; at n=P+1 use the same v,j with t=3.
* At n≡0 mod 4 take t=3,v=n−2,j=0.
* If n≡2 mod 4 and n−2 is not a power of two, take t=3,v the largest power-of-two bit of n−2 and j=n−2−v. Here j≥4 is a multiple of four with j+3<v, and its high bits certify the intersection with v−4.
* For n=N+2 with N≥8 a power of two, add the t=3 rows with (v,j)=(N+1,0),(N,1). This gives z²Y^N, leading degree N+2. For the exceptional degree 6, add the t=1 rows (v,j)=(5,2),(6,1), giving zY^5.

These checks also cover P=8. There are precisely P−3 distinct degrees. Conversely every earlier mask misses the two outer sources and has even weight, giving the matching rank upper bound.

**Scope.** This optimizes reusable later gates in a family of mixed experiments. It does not say two physical evaluations suffice, and it does not say the sign references are realized by actual consecutive primes.

**Archive draws.** The [one-run Pascal streaming order](https://github.com/eliottcassidy2000/math/commit/19c98bff73f233d118a1ee0d45d8d9b8cf8d4124) separates state size from the legal order of reads; here a shared witness is reusable, but a rank basis still needs separate earlier measurements. The [named Zeckendorf wrap recovery](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da) distinguishes the marked address from its cycle histogram; the endpoint argument here similarly forces the coordinate of a reusable witness. The [Jacobi run-observer compound](https://github.com/eliottcassidy2000/math/commit/e02f4f5b137eda4c1cd7b15d995d8fcbcf5a6965) changes coordinates to expose a signed path ledger; the polynomial (Y^q/z) factors the common bridge and lets neighboring leading terms expose missing degrees exactly.


## Width eight: exact limit of one shared strictly-later setting

[Euler's folded two-witness setting](https://github.com/eliottcassidy2000/math/blob/ce42828e9d8aad289edd65846848cfcc0c9835ae/research/gilbreath-folded-later-witness-four-read-bank.md) gives full rank for P≥16 but rank four at P=8. Four is in fact optimal over **all** such shared settings at P=8 with the penultimate reference, regardless of how many later gates are permitted. If a setting includes a gate of height at most two, every strictly earlier experiment has height at most one, with only three invisible gates available. If its minimum height is at least three, the only active witnesses are (3,1),(3,3) (the sole invisible gate beyond height three, (5,1), is inactive). To touch both end-adjacent sources it must include both. This particular setting gives rank four, not five: among height-one and height-two earlier masks the three height-one bits are kept, both height-two bits survive or cancel according to the bridge; explicitly the surviving masks are {1,2}, {5,6}, {2,4}, {3,5}, while {3,4} reaches both and cancels. Thus two different settings are needed at width eight for the full mixed image, although only two reusable physical later witnesses are needed at any width. Here “strictly later” means every gate in the shared setting is later than the earlier selected gate. This is distinct from the attainable fourth digit of a single row on one fixed mod-eight fiber.
