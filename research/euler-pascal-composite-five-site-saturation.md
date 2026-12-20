# Five-site antidiagonal carry ties are rigid at full capacity in every odd base

The [composite-base exceptions](https://github.com/eliottcassidy2000/math/blob/5dd4028aff6de2a21ac61ee05948a9931a7b2a61/research/pascal-composite-shortest-antidiagonal-five-site-families.md) are necessarily zero-free at length five. Moreover, when the prescribed even-position sum saturates its capacity, no such exception exists: for h=(q−1)/2≥2 and ledger (2h,−2h), the only tied words of length five in **every odd base** are

    (h,−h,h,−h,0) and (0,−h,h,−h,h).

Negation gives the negative ledger. The prime-base proof uses a unit restriction; the proof below instead uses a size inequality, so it also applies when q is composite.

## Any zero already forces reflection

For any positive five-site ledger (s,−s) with h<s≤2h, both even digits are strictly negative and at most one odd digit can be zero, since otherwise the positive odd sum could not exceed h. If a zero occurs, contract it with its cyclic neighbors by K(2a)K(0)K(2b)=qK(2(a+b)). The remaining triple still has sum zero, so its trace is eight times the product of its centered digits. The two unmerged digits are nonzero, hence the merged pair must sum to zero. An interior odd zero would have two negative neighbors and cannot work. At either endpoint the contraction forces its two cyclic neighbors to be complementary; total sum zero forces the other pair to be complementary too. This classifies the zero-containing branch for every odd base.

## Full capacity rules out the zero-free branch

Both even digits now equal −h. Write the word (a,−h,c,−h,e) with a+c+e=2h. Since all three odd slots are at most h, they are nonnegative. In the zero-free branch they are strictly positive. The five-cycle trace formula in the linked note simplifies to

    ae(4hc−2q)=q c(h−c),     q=2h+1.

If c=1 the coefficient on the left is −2 and the right side is positive. If c=h, the right side is zero and the left coefficient is positive for h≥2. In the remaining case 2≤c<h we have h≥3. From (h−a)(h−e)≥0 one gets ae≥h(h−c). The coefficient 4hc−2q is positive, so a necessary inequality is h(4hc−2q)≤qc, or c(4h²−q)≤2hq. This already fails at c=2: 2(4h²−q)−2hq=4h²−6h−2>0 for h≥3. Thus there is no zero-free tie at full capacity.

This is an exact exclusion for five-site words, not a classification of lower-capacity composite ledgers or a statement about prime gaps.
