# Exact worst Smith loss at every cover excess and prime-power capacity

This sharpens [Cauchy's corrected prime-power profile](https://github.com/eliottcassidy2000/math/blob/410c52f16efaea74463a8bd6b758b2d226a23d06/research/cauchy-wired-smith-exact-cover-load-law.md) and extends [Littlewood's exact finite capacity-four bound](./littlewood-wired-exact-cover-sharp-finite-excess.md). Only the exact-cover gadget with universal fillers is considered. The rows are (P−1)-sets of elements, the capacity is P=p^h, the universe has q(P−1) elements, and s=τ−q is the minimum cover excess. Write W_P(s) for the largest possible optimal p-adic loss among these boards at fixed s.

**Theorem.** At every odd prime p and h≥1,
```
W_P(s) = ((P−1)/(p−1)) s.
```
For binary P≥4,
```
W_P(s) = (P/2−1)s + max(0, floor(s/2)−1).
```
At binary capacity 2 the (P−1)-sets are singletons, so s=0. In particular Cauchy's maximum over asymptotic profiles is (P−1)/(p−1) at odd p, and (P−1)/2 at binary P≥4. The formulas here are finite and sharp, not just asymptotic.

## Fixed-allocation cost

Choose an allocation of elements using a minimum cover S, which is possible by assigning every element to a containing row in S. Every row of S has a private element *relative to S*, since deleting it would otherwise leave a cover; its assigned load is therefore nonzero in every allocation to S. For each used row let w_i=P−1−i_i where i_i is its element load. Then Σ w_i=(P−1)s. By the [universal chunk transport lemma](./moonshine-general-open-leg-smith-via-chunk-transport.md), the exact loss after filling the universal legs equals the sum over D=p,p²,…,P of
```
[ (P/D)s − Σ_(used i) floor((w_i+1)/D) ]_+.
```
Indeed an unused row has residual P and a used row residual 1+w_i. At each scale the unmet column chunk count is the number of full-column chunks minus the number of residual-row chunks. The same allocation minimizes all scale deficits.

## Odd primes: every scale can saturate

The elementary upper bound is Σ_D P/D times s. For equality, take m=(P−1)s+1 rows, each with P−2 private elements and one common spine element. All rows are forced. The ground set has (P−2)m+1=(P−1)(m−s) elements, so q=m−s. Every vacancy is zero or one; hence floor((w_i+1)/D)=0 at every D≥p≥3, irrespective of where the common element is assigned. This attains the stated upper bound.

## Binary digit two: reserve one more unit of carry capacity

The scales D≥4 cost at most (P/2−1)s in total. At D=2 the subtracted sum is Σ ceil(w_i/2). Write B=(P−1)s and let b count odd w_i. This sum is (B+b)/2. We can choose an assignment on a minimum cover with:
- b≥2 when s≥2 is even;
- b≥3 when s≥3 is odd.

For even s, if all w_i are even, some element is shared in the cover (B>0 means overlap). Transfer it from its assigned row to another containing row. Both vacancies remain legal because the donor retains its relative-private element. This makes two vacancies odd.

For odd s, it is enough to treat b=1, with odd row O. If any shared element can be transferred between two even rows, do so. Otherwise every transferable element has O as its owner or its only other row. There is an even row A with positive vacancy, because the sole O can have vacancy at most P−2 whereas B>P−2. Evenness gives w_A≥2, so A is missing at least two different shared elements, both owned by O. There must also be another even row B' participating in overlap; otherwise every overlap would be between O and A and their total shared load would be at most P−2. Pick a shared element involving B', then transfer one of A's two missing elements *different* from that chosen element from O to A. This moves the odd vacancy from O to A. The chosen element can now move between O and B', both even, making two further odd vacancies. None of these transfers affects the minimum cover or removes its private elements.

Therefore the D=2 term is at most max(0, floor(s/2)−1). For s=0,1 the elementary bound using just b≡s mod 2 already gives zero.

## Sharp binary boards

For even s≥2 take m=(P−1)s/2+1 compulsory rows, each with P−3 private names and the same two shared spine names. The ground set size is (P−3)m+2=(P−1)(m−s). Every vacancy is at most two, so all higher scales reach their upper bounds. At D=2 the sum of floor((w_i+1)/2) is at most m and equals m when the two shared names go to distinct rows. The deficit is max(0,s/2−1), exactly as needed.

For odd s≥1 take m=((P−1)s+3)/2 rows. All but one have the same two spine names and P−3 private names; the exceptional row has just one of those spine names and P−2 private names. The ground set now has (P−3)m+3=(P−1)(m−s) elements. All vacancies are still at most two. The D=2 sum can again reach m: assign the two shared names to different ordinary rows, leaving the exceptional row at vacancy one. This gives max(0,(s−3)/2). No placement can do better in either book because each used row contributes at most one at D=2 and zero at all higher denominations beyond the baseline. The case s=0 has zero loss by exact cover.
