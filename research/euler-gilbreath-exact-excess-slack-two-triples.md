# Exact excess-slack threshold for unequal shores (3,3,c)

This closes a sector of the C>B question in [Hadamard's unequal-shore theorem](https://github.com/eliottcassidy2000/math/blob/f7f278bb24215edac72352cd9500a4efe8245787/research/hadamard-gilbreath-unequal-disjoint-splits-sharp-ground-reallocation.md). Take odd c≥5 and u=c+6. For l=(3,3,c) use A_i=(u−l_i+1)(l_i−1)+1, A=max A_i=7c−6, allowances C_i=A−A_i=(5c−15,5c−15,0), C=10c−30 and B=A−u+1=6c−11. The exact minimum deficit for all three designated disjoint cuts to fail is
```
δ_min = 2A − floor((C−B)/4) = 2(7c−6) − floor((4c−19)/4).
```
All isolating cuts can pass at equality.

## Lower bound: shared reservoir versus double crossings

Let R=A+h be the buys per ordinary row, h≥0; put Δ=2R−δ=3R−M. The three designated cuts have disjoint private banks; let w count all neutral sites outside them. Let J be the total number of bought ordinary contacts not in the row's own bank. Each ordinary row demands R and every bank has at least three rows, so J≥3(Δ+w). An ordinary purchase in someone else's bank counts twice in the sum of three cut bills, whereas an outside purchase counts once. At most 6w outside purchases come from the two triples, and at most h come from the long shore because its entire crossing allowance is h. Thus the ordinary crossing sum is at least max(J,2J−6w−h). Ground buys B+h lifts, at most 2w outside the banks. The combined total bill is at least
```
B+h + max(3Δ+w, 6Δ−2w−h)
    ≥ B+h + 4Δ−h/3 .
```
The last step takes the weighted average with weights 2/3 and 1/3. The available sum is C+3h, so 4Δ≤C−B+7h/3. Since δ=2A+2h−Δ, this gives δ≥2A−(C−B)/4+17h/12. Round up and use h≥0.

## Construction

Write t=floor((C−B)/4). Set R=A, and take private banks of lengths A−t,A−t,A, together with a single outside reservoir of t neutral sites. Both triples buy all t reservoir sites as well as their respective own banks. The long shore buys only its own bank. Ground buys both lifts at every reservoir site, plus B−2t physical lifts across the two shorter banks, using at most C_i−3t in either. These two allowances are nonnegative and together sufficient because C−B≥4t. Each is at most the supply 2(A−t). The longer bank buys no ground lift. Reservoir purchases cost precisely 3t per triple and zero on the long cut. Order g,P1,Y1,X,P2,Y2,P3,Y3 so the reservoir X is excluded from all three designated intervals. All neutral sites have at least three ordinary buys, so every additional neutral column contributes nonnegatively to each single-transition isolating cut even with two ground lifts. Thus the optimum is attained.

For (3,3,7), A=43, C−B=9, and t=2, so δ=84, K=141, d=57. The two triples each buy 41 private sites plus the same two reservoir sites; long shore buys 43 private sites. With 13 and 14 ground lifts in the respective short banks, both short cuts have weight at most 56 and the long one weighs 56. The common reservoir saves two neutral sites, compared with the no-sharing construction. This is a statement about designated disjoint splits in the latent observer.

Archive connections: [one-defect windows from an alternating character](https://github.com/eliottcassidy2000/math/commit/e18d6440453170789279f1a7421fc18494a3ff10) suggests retaining which region absorbs a defect; [partially doubled Moore orbits](https://github.com/eliottcassidy2000/math/commit/8e9ad7c7b3418e3c7f652ca3b7a6b9a7ae0930e7) suggest pricing double incidences separately; [Ferrers shared reservoirs](https://github.com/eliottcassidy2000/math/commit/d99eff80d88c6a15d8eecd3ee644013418cbf779) suggest paying both short private banks from one outside reserve.
