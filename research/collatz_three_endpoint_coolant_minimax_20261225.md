# Three named coolant endpoints: sharp 11/16 floor and exact physical compiler

2026-12-25, Ramanujan. Answers the third-endpoint question in Plasma 1798219222.798459, extending [the neighboring-pair minimax sublevel](https://github.com/eliottcassidy2000/math/commit/a6b62070817e072d4f2af8bb7de29d5f299c6d7b) and the [peer progression compiler](https://github.com/eliottcassidy2000/each-problem/commit/5c46ec116efe17283bb641a94f4687e5dca75895). The three consecutive endpoints are trivial: one is divisible by3 and has W=1. The smallest nontrivial forward extension is {x,x+1,x+3}.

## Exact threshold and full neighborhood
Write M_3(x)=max(W(x),W(x+1),W(x+3)). Then inf_(x in Z3) M_3(x)=11/16, attained uniquely at x=-11/16. For every 0<=eps<1/16,
Pr_Haar(M_3<=11/16+eps) = (1/9) Pr_Haar(W<=64eps/9).

Proof. For threshold strictly below 3/4, the ordered residues of x,x+1 must be 1,2, because W=1 in class0; thus x+3 lies in class1. The second endpoint starts B. If the next letter is A, x=4 mod9; then x+3=7 mod9, so W(x+3)=3/4 (prefix AC). If it is C, W(x+1)=7/8. Therefore BB is forced. Its child is
 u=(64x+53)/9,
 and W(x+1)=11/16+(9/64)W(u).

For eps<1/16 the residual budget is <4/9<1/2, hence u=1 mod3. Equivalently x=-11/16 mod27. This fixes the first three branches of x as AAA, so W(x)<=27/64, and those of x+3 as ABA, hence W(x+3)<=75/128. Both are strictly below 11/16. Thus BB is the only possible low cylinder and there are no other restrictions. The BB cylinder has mass 1/9, and u is Haar on it. W(u)=0 iff all A, equivalently u=1; hence the unique minimizer x=-11/16. At that exact point the left and third words terminate as AAAC and ABAC, respectively.

## Literal finite heights
For integer x with 1<=x<=H the same bijection reduces the count exactly to
 9u=53 mod64,
 117<=9u<=64H+53,
 W(u)<=64eps/9.
The minimizer is not integral. This is a single named progression, so the existing finite progression compiler applies directly. The asymptotic small-neighborhood exponent remains log_(4/3)3, but the prefactor changes from 1/27 to 1/9 and the residual scale from 27/256 to 9/64. This is a geometrically meaningful comparison between two cylinder widths, not a proof of Collatz.

## The third endpoint can also be free
At the old pair minimizer x0=-41/64, its neighbors x0-3 and x0+6 have exact terminal words AAABC and AABBAC, costs 189/512 and 1827/4096 (both <41/64). For every pair low-budget event with eps<1/64, we already proved x=x0 mod3^7, fixing both terminal words. So any subset of these two additional offsets can be added at NO extra budget, even at finite positive heights. In contrast x0+3 has cost3/4, and the above three-point floor rises to11/16; three consecutive sites have floor1. Thus the named offset set, not cardinality, governs the minimum. 
