# Sliding a Gilbreath mark is no better than centering it, but pooling has an exact break

[The central-mask carry law](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md) and [exact mean savings](https://github.com/eliottcassidy2000/math/blob/13a637ec5e800b128a1b808eff8938c980b00234/research/gilbreath-central-mark-exact-mean-savings-and-conditional-scale-law.md) keep one mark at the middle window. Allow a mark anywhere at the same depth s on two-value input. Can an off-center mark help a scale where the center fails? What if we use many such marks and no direct reads?

The data are arbitrary binary cells on indices 0,…,3s (arbitrary two values with those cells encoded as bits). Absolute differences on this alphabet are XOR. Endpoints 0 and 3s are known. Ask for the apex at depth 3s. A depth-s mark at offset u∈[0,2s] is the parity of u+Sub(s), where Sub(b) consists of nonnegative submasks of b. This is an actual same-depth window, not an arbitrary pooled parity query.

## Sharp overlap for any two Pascal masks

For arbitrary nonnegative integers R,T and any shift u≥0,
```
|(u+Sub(R))∩Sub(T)| ≤ 2^popcount(R & T),
```
with equality at u=0. Proof: scan binary digits from low to high, carrying in the addition u+x with x a submask of R. A free bit of x at a position set in R but absent in T is uniquely forced by the requirement that the output bit vanish (or no completion is possible). Only the bits in R & T can branch. At zero shift every assignment to those bits works. The stronger containment test is
```
u+Sub(R) ⊆ Sub(T)  iff  R, u, and u+R are all submasks of T.
```
Necessity of R comes from the sharp bound, and the endpoints are in the window. Conversely at any bit absent from T, both u and x have a zero. The incoming carry for x is at most the incoming carry for R, since each lower prefix of x is at most that of R. That carry must be zero from the endpoint u+R. Thus no completion can set any forbidden bit. Knowing these two endpoint addresses without the named depth mask R is not sufficient.

## Best one mark: center remains optimal

Let A=Sub(3s) and B=u+Sub(s), omitting from both the two already known endpoints. The exact direct-read bill, even with feedback, is min(|A|, |A symmetric-difference B|). Indeed at each successful leaf, the target parity must lie in the span of its queried coordinate parities and the one supplied parity. If it does not, two binary assignments give the same leaf and different targets. Taking either displayed coordinate set attains the lower bound without adaptivity.

If s has adjacent 1 bits, use the least adjacent pair, at i and i+1. There is no carry below this pair in s+2s. Bit i+1 of 3s is zero whereas it is set in s. Thus every translate overlaps the apex mask in at most half its sites. Removing a known endpoint reduces both the overlap and the window size by one, so never turns this into positive savings. No placement helps, not just the middle one. If s has no adjacent ones, u=s puts all 2^popcount(s) sites of the mark in the apex support, strictly interior: s+x assigns each original 1 bit either to its own position or to the next position, which are disjoint pairs. This realizes the largest possible saving. Hence the known optimal central-mark direct read budget is unchanged even if the lower window may slide adaptively.

## Zero direct reads: the exact number of same-depth pooled marks

Represent a set of coordinates by its polynomial over F_2. The apex corresponds to (1+X)^(3s); an allowed mark is X^u (1+X)^s. A chosen set of marks computes the apex using only those parities and known endpoints iff their sum differs from the apex by ε_0+ε_1 X^(3s). In particular that endpoint term must be divisible by (1+X)^s. A single endpoint term never is. The pair 1+X^(3s) has exact multiplicity 2^v_2(s) at X=1: write 3s=2^v v' with v' odd. Thus:
- If s is not a power of two, neither endpoint can be used to alter the required sum. The only quotient polynomial is (1+X)^(2s). Exactly **2^popcount(s)** marks are needed, at the unique offsets Sub(2s).
- If s is a power of two, the two known endpoints leave X^s(1+X)^s, so the middle window alone suffices. At least one mark is necessary because the apex has two unknown interior bits.

This lower bound holds with feedback selection of pooled marks as well, by the same linear-span requirement at each leaf. For example, s=3 has no useful one-window saving, but with zero direct reads exactly four windows are necessary, at offsets 0,2,4,6. At s=21 the one-mark optimum still costs 54 direct reads, but eight pooled depth-21 windows and no direct reads suffice. Costs here count queries, not the width or expense of producing each mark.

The general overlap and containment identities were checked on all 1,030,301 triples 0≤R,T,u≤100. The polynomial argument does not represent the signed integer absolute differences on larger alphabets, let alone certify the prime leading wall.
