# A safe ten-set at order 40 with fourteen arbitrary free edges

**Proved.** A graph of order n>=40 and maximum degree 9 containing at most **14 free edges** has a set of size ten containing no ambient maximal clique of size at least two. A free edge is an edge in no triangle. No assumption on maximum-degree endpoints, regularity, or placement is imposed. This is a **swap theorem**, not a one-vertex extension of a whole maximum-degree neighborhood. It combines the [clean-class exchange for a free matching](https://github.com/eliottcassidy2000/math/commit/82edb4202882b8ceecba7793216b69992118aa56) with an isolate-bank and low-degree outsider argument. The [six-edge theorem](https://github.com/eliottcassidy2000/math/commit/4e31c308a8b3ab3299764bf16f86b5ff1563c782) has the stronger output of a one-site extension. Unrestricted Erdős #151 remains open.

## Common setup

Assume there is no safe ten-set. Fix a degree-nine vertex v. Set S=N(v), U=V−(S∪{v}), u=|U|>=30. In G[S] let X₀ be the isolates, t=|X₀| and T=S−X₀, A=|T|=9−t. Exactly the t edges from v to X₀ are free. An outsider is exceptional if it has a free edge into S, ordinary otherwise. Write b for the number of exceptional outsiders, b₀ for those with no neighbor in T, and D for the total degree deficiency from nine in T. For the active link put X=2e(G[T])−A>=0, of the same parity as A.

An ordinary outsider sees a link edge in T, or S plus that outsider would be safe. Thus 2(u−b)<=7A, and b<=14−t. These inequalities give t<=3 (already for t=4 they read 40<=35). Each zero-T exceptional outsider can be assigned to one free neighbor in X₀. Each resulting group is independent, since two adjacent neighbors would put their free incident edges in a triangle. If a group has t+1 members, adding them all to T is safe. Hence b₀<=t².

Let r be the surplus of T-contacts above two per ordinary site and one per exceptional site outside the zero-T group. The total capacity gives
```
r + D + X <= 7A − 2u + b + b₀.
```
Let C count ordinary outsiders seeing exactly the two endpoints of one link edge in T, called clean sites. Then C>=u−b−r. A class of t+2 clean sites on edge ac gives a safe ten-set: discard X₀ and a, retain T−a and add the class. Every clique of size at least two meeting the new sites extends by a, while old cliques extend by v. Thus without a safe set each edge has at most t+1 clean sites.

For t>=1, substituting the nonnegative surplus bound to deal with the negative coefficient of X gives
```
C − (t+1)e(G[T])
 >= (t+2)u − (t+3)b/2 − (t+1)b₀/2 − 4(t+1)A + (t+1)D/2.
```
For t=3 the right side is at least 150−3·11−2·9−96=3, proving the claim. For t=1 and t=2 we handle the tight ranges below.

## Unmarked center: a much larger budget

For t=0, b₀=0 and a simple exception (one T-neighbor) necessarily has a free edge to its unique parent. Two simple exceptions at the same parent are independent and, after omitting that parent, can both be added. Also a simple exception plus a clean visitor at an edge incident to its parent gives a safe set after omitting that parent: the two new vertices cannot be adjacent because of the free edge at the simple exception. In a counterexample, C is the number of occupied clean classes (at most one per edge), and the number s of simple exceptions satisfies
```
s <= 9,       s <= 2(e(G[T])−C)=9+X−2C.
```
Nonclean ordinary outsiders and nonsimple exceptions consume separate surplus units, so s>=2u−b−63+D+X−C>=27−b+D+X−C. Comparing the three bounds gives
```
18−b+D+X <= C <= b−18−D.
```
It follows that 2b>=36+2D+X, which is impossible for b<=14. This particular center argument in fact works whenever b<=18, since X is odd and at least one.

## One isolate

Now A=8 and exactly
```
C−2e(G[T]) >= 3u−64−2b−b₀+D >=26−2b−b₀+D.
```
If b<=12 this is positive. The only remaining case has b=13, t=1: the total free-edge budget is exhausted. In particular **no edge within U is free**, since at least one distinct crossing free edge is needed for every exceptional outsider. Also b₀<=1. Let z count exceptions outside the zero-T group having at least two T-contacts. Since nonclean ordinary outsiders and these z exceptions spend distinct surplus units,
```
z <= r−(u−b−C) <= C−8−X+b₀−D.
```
If C=2e(G[T]) or more, then z<=1 unless a class already has three clean sites and gives the answer. At least b−b₀−z>=11 exceptions have exactly one T-contact. At most eight exceptional vertices have a free edge to the unique isolate (it already neighbors v), so at least three of these simple exceptions have their free edge to their T-parent. Any such parent has an incident link edge with two clean visitors, and adding those two plus the simple exception after deleting its parent and X₀ gives a safe set.

It remains that C<2e(G[T]). The bound above forces C=2e(G[T])−1, b₀=1, D=0; also z=0. Exactly one link edge has only one clean visitor; all others have two. Let y₀ be the zero-T exception. Among the twelve simple nonzero-T exceptions, at least five have a free T-parent, since at most seven others can have a free edge to the isolate after accounting for y₀. If any of these parents is incident to a full clean class, the preceding exchange works. Otherwise there are at most two such parents (the endpoints of the one deficient edge), so choose two simple exceptions with a common parent a, and add those two plus y₀ to T−a. The two simple exceptions are independent. Their possible edges to y₀ are not free, and there are no other new cliques: all three outsiders have no retained T-neighbor. This is a safe ten-set.

## Two isolates

Here A=7. The common bound is positive unless b=12 and b₀=4: indeed it is at least 36−5b/2−3b₀/2, with b<=12 and b₀<=4. In this last case all fourteen free edges are again accounted for by incident and crossing edges, so no edge within U is free. If C>3e(G[T]) there is already a clean-class exchange. Otherwise equality must hold in the lower bound, forcing C=3e(G[T]), D=0, u=30 and X=5 (the tight surplus capacity). Thus there are six edge classes, each with exactly three clean sites.

Pick a zero-T exception y. At least one of its neighbors is an isolate, so y has at most eight neighbors in U. It cannot meet two members of each of the six disjoint clean classes. Take a class it meets in at most one vertex, discard one endpoint a of the corresponding link edge and both isolates, and add the three clean sites and y. Old cliques extend by v; cliques not using y but using a clean site extend by a. Since y has no retained T-neighbor and sees at most one added site, the only new possible clique through it is a single edge in U, not free. Hence the set is safe, completing the proof.

No graph census or claim of sharpness of fourteen is used.

## Addendum: fifteen arbitrary free edges suffice

The same setup in fact handles f<=15. The isolate bound is still t<=3. The t=0 argument is unchanged. At t=3 the generic bound is positive unless u=30,b=12,b₀=9,D=0. There the capacity gives X<=3, and X is even, so the bound before eliminating X is C−4e>=3−X>0.

At t=2, f<=15, all cases with b<=11 are already strict in the generic bound (its right side is at least 36−5b/2−3b₀/2). The b=12 case of the fourteen-edge proof needs one adjustment: at most **one** edge in U might now be free. Choose a zero-T exceptional y not incident to that edge (there are four choices), and use the same three-clean-site exchange. When b=13 all fifteen free edges are accounted for, so none lies in U. If no clean class has four sites, each full class (three clean sites) must meet any given zero-T outsider y in at least two neighbors, else the preceding swap works. Each y has at most eight neighbors in U, so there are at most four full classes. If b₀=0 the generic bound is already positive. For b₀>0 we obtain
```
C <= 2e+4,   C−2e >= 34−2b−b₀+D >=4.
```
Equality forces b₀=4 and four full classes, and every zero-T outsider spends all eight possible U-neighbors in those classes. Thus the four zero-T outsiders are independent. Add any three to T to get a safe ten-set.

At t=1 with b<=12 use the original proof. At b=13 it applies with at most one free edge in U: only the last equality exchange uses edges there, and in that case the useful parent has at least three simple mates (five marks on at most two parents). Choose two whose possible edges to the zero-T site are not the one free edge in U.

It remains t=1, b=14; again no edge in U is free. Write g_e for the clean count on each active link edge e and put F=Σ_e(2−g_e), nonnegative if the three-clean-site move fails. The incidence inequality gives F<=2+b₀−D<=3. Let S_* be the number of simple exceptions whose unique T-parent is a free neighbor, and let s_a count these simple exceptions at a. The earlier inequality on non-simple exceptions now reads z<=2+b₀−D−F. At most eight exceptions, including all b₀ zero-T sites, can use their free edge to the isolate. Thus S_*>=b−z−8>=4−b₀+D+F. On the other hand, each parent has s_a<=2 (three mates give the swap), and an incident edge e=ac must satisfy s_a+g_e<=2. Indeed any combination of three from the clean class and simple mates at a gives the swap: all simple mates are independent and are nonadjacent to any clean site that sees their free parent. Sum over incidences to obtain
```
S_* <= Σ_a s_a deg_(G[T])(a) <= 2F.
```
Consequently F>=4−b₀+D. The only possibility is b₀=1,F=3,D=0 with equality in these inequalities. Every positive parent is then a link leaf, with s_a=2−g_e for its unique edge; every deficient edge has both endpoints marked. If a parent has two simple mates, add them and the zero-T exception after omitting that parent and the isolate. If not, choose a deficient edge with one clean site and a simple mate at one endpoint, omit that endpoint and the isolate, and add the clean site, simple mate and zero-T exception. The first two added vertices are nonadjacent, as are the two-mate pair in the other case. The zero-T exception therefore creates at most edges within U, which are not free. All remaining cliques extend as in the original swap proof. This proves the fifteen-edge result, still with no claim of sharpness.
