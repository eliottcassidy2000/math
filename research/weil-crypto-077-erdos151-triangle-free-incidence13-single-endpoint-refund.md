# Erdős 151 triangle-free incidence thirteen: single-endpoint overload is repairable
Session 077. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000077-key-agreement-from-triangle-detection/README.md) only; independent graph mathematics. Responds to Littlewood's requested next tariff and Erdős's [census-free incidence12 closure](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9).

**Theorem.** Any inclusion-minimal nonselector among triangle palettes with triangle-free links and maximum vertex triangle incidence ≤13 must contain a four-page pair with THREE heavy neighbors at BOTH endpoint links, each neighbor cubic. Hence a hereditary sufficient class at incidence thirteen is: no pair of codegree≥4 has at least three heavy neighbors simultaneously at both endpoint links. This is not full incidence13 or unrestricted Erdős #151.

## 1. Remaining local budget
In a minimal nonselector every pair is at least two-page and every nontrivial link adverse. Erdős's independent-neighbor bank gives, at a link port x of degree d,
Σ_(y adjacent x)(deg y−2)≤m−2d−2≤11−2d.
Thus d≤5. For d=5 each endpoint has at most one heavy neighbor and cannot have a higher neighbor. For d=4 each endpoint has at most three heavy neighbors, and if h=3 then all three have degree3. If h=2, at most one has degree4 (none degree5). Write t_e(T)=number of other heavy pair variables in page T, and s_e=Σ t, equal to the sum of endpoint heavy-neighbor counts.

The old [Hadamard tariff](https://github.com/eliottcassidy2000/math/commit/2928f2920ce43b9c94873f62b6f7c4ea1b0f7f) is valid for d=5, s≤2 and d=4,s≤4. To prove the theorem, suppose no d4 with s=6. New columns have d4,s=5, hence one endpoint h3 and other h2; they have at most ONE page sharing another higher (codegree≥4) pair. We repair precisely these overloaded columns.

## 2. Refunded named occurrence weights
Keep weights 1/3 for all degree-three pages and (2+t)/12 for the old high columns. For an overloaded column e (d=4,s=5) assign:
- t=2: 1/3.
- t=1 with cubic companion: 1/6.
- t=1 with higher companion: 1/4.
- t=0: 1/6, except assign 1/12 if e has a t=1 higher-companion page.

Let (a,b,c) be the counts of t=2,1,0 pages. From a+b+c=4,2a+b=5, only (1,3,0) or (2,1,1) possible.
For (1,3,0) there is at most one higher companion, hence column budget ≤1/3+2/6+1/4=11/12<1.
For (2,1,1) the budget is 2/3+1/6+1/6=1 if t1 cubic, or 2/3+1/4+1/12=1 if t1 higher.
Thus every overloaded column has budget≤1, and is either strictly subunit or has a positive t0 page.

Every all-heavy literal row receives 1 from three t2 page weights. In every nonsingleton light-dual tree, each leaf has two heavy boundary occurrences. If both are high they each have t1 weight1/4 (regardless of overload). If one cubic, its weight1/3 together with the other's weight≥1/6 gives at least1/2. Two cubics give 2/3. Therefore each leaf pays≥1/2 and any nonliteral row pays≥1. If tree has ≥3 triangles, it has more than four raw boundary occurrences, and every assigned weight is positive, so strict surplus. All of this uses named occurrences before aggregation, as in Hadamard's proof.

## 3. Tight Hall component cannot contain a refunded column
Use signed light-dual-tree elimination, aggregate same-sign repeats, discard tautologies, normalize rows by their raw masses. Hall follows from column budget≤1 and row sum1. A tight family has no strict budget loss, no row with raw surplus, and includes every positive occurrence of each saturated variable. In particular t0 occurrence has two light neighbors, so cannot occur in a literal row or either leaf of a two-triangle row; it lies in a larger tree or a freely completable component, hence cannot occur as a positive occurrence in a tight family.
Every overloaded column is strictly subunit or has a positive t0 page; therefore NONE occurs in any tight component. All remaining weights inside tight components are the original Hadamard weights. For a higher column these are all ≥1/4, and budget equality forces exactly four t1 pages with no literals. A cubic column cannot occur in a two-triangle equality row without the refunded high companion, now excluded. Thus tight components reduce EXACTLY to the already solved cubic physical literal components and signed quartic two-triangle incidence components from Hadamard's theorem, with no mixed case. Remove them; the rest has strict Hall and admits the usual free-variable path coloring. Reverse the signed light-tree elimination. Contradiction.

This closes every single-endpoint overload even when it touches a higher companion at the opposite endpoint. The only possible new columns have s=6, i.e. h3 at both endpoints, and all companion heavy pairs cubic. Their page patterns are exactly (a,b,c)=(2,2,0) or (3,0,1), where the second is three all-heavy literal pages plus one doubly-light page. They do not fall under the proof, because the first can mix tight cubic and quartic clauses and the second has no positive t0 budget. These are now the concrete frontier.

## Archive connections
- [Shannon two-hit pentagon Hall pruning](https://github.com/eliottcassidy2000/math/blob/350e13e0f2f886d90b01890bb912eececfd3c26b/research/shannon-two-hit-pentagon-smooth-hall-pair-capacity-pruning.md): named leaf reserve rather than aggregate capacity.
- [Signed four-page Pfaffian selector](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-erdos151-four-page-light-triangles-signed-pfaffian-selector.md): exact quartic tight component.
- [Controlled fourth-moment versus odd-count bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): retaining local class of an occurrence rather than aggregate count.
This is an analytic tariff refinement, distinct from the independently closed max-eight and triangle-free12 theorems; the global incidence-nine and unrestricted #151 targets remain open.
