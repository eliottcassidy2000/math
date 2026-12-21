# Collatz inverse fibers: two overlapping unit transfers suffice

[Principia's read-only public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) isolates stationary inverse-fiber extinction. [Riemann's two-letter result](https://github.com/eliottcassidy2000/math/blob/e78b7f828e23b861641da3a56ee9a163df21b4a5/research/riemann-principia-collatz-equal-budget-endpoint-transfers.md) proves a single transfer ending at valuation index j must move a multiple of 2·3^j to leave the full endpoint class unchanged. Moving two *overlapping* units is different: at every position there is a three-letter switch of total moved mass exactly two, and it gives a strictly smaller predecessor in the common fiber.

## Exact local rule

Use the same notation as Riemann: a word a_0,…,a_(r−1) of positive valuations, A_l=sum_(j<l) a_j and carry C=sum_(l=0)^(r−1) 3^(r−1−l)2^A_l. For fixed total A_r and sufficiently large odd endpoint z, the exact predecessor is (2^A_r z−C)/3^r; the endpoint condition is 2^A_r z=C mod 3^r. The backwards recursion proves integrality and exact positivity of the valuations (once the intermediate starts are positive).

The switch replaces (a_i,a_(i+1),a_(i+2)) by (a_i+1,a_(i+1)+1,a_(i+2)−2), with a_(i+2)≥3. The only prefix changes are +1 at i+1 and +2 at i+2. Thus
```
C'−C = 2^A_(i+1) · 3^(r−i−2) · (1+2^a_(i+1)).
```
It preserves the odd endpoint class **iff** a_(i+1) ≡ 3^(i+1) mod (2·3^(i+1)): when that middle valuation is odd, v_3(1+2^b)=1+v_3(b), and for even b it is zero. The change is positive, so whenever it preserves the endpoint, the new predecessor is strictly smaller. No nonzero move of mass one can do this, since a move of mass one is a single two-letter transfer by one.

Example: changing (1,3,3) to (2,4,1) moves only two halvings and lowers 51 to 49 in the depth-three fiber of 11. Their odd trajectories are 51→77→29→11 and 49→37→7→11. They have total valuation seven. The carry change is 54, hence difference two. This is one smaller *same-depth* predecessor, not a first drop on the trajectory of 51.

## A linked bank of k switches

Use starts i=0,2,…,2k−2 in a word of length 2k+1. Set a_0=1, all other even-indexed valuations to 3, and a_(2j+1)=3^(2j+1). Every switch adds on its first and middle slots and removes two from the final slot. Adjacent switches share one even-indexed slot; the shared slot is legal in all combinations. Earlier switches are wholly before the current prefix A_(i+1), including its last changed letter, so they do not change that prefix. Later switches do not reach it. No other switch changes a middle slot. Hence the carry increments are additive; every new selected switch strictly lowers the predecessor. All words are distinct (their middle slots already distinguish them), so at a large common endpoint their actual predecessors are distinct by determinism of the odd map.

Exact total valuation:
```
1 + 3k + 3(9^k−1)/8.
```
This produces 2^k predecessors with one fixed total valuation and one fixed odd depth. Its leading budget is half the earlier optimum for disjoint two-letter switches (that earlier result holds in its class). It does not claim an optimum among all overlapping switches. Replay checked all 62 marked words for k=1,…,5, their carry congruences and distinctness; totals 7,37,283,2473,22159.

## Archive transfers

- [Marked Collatz same-address budget](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): preserving total valuation alone is weaker than preserving the ternary endpoint; the above only holds because the two signed prefix carries cancel the right higher digits.
- [Ferrers paired carry intersections](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md): neighboring moves can share a coordinate without changing a later accumulated prefix. The cancellation here is exact, not just parity.
- [Hidden-pair signed cut trades](https://github.com/eliottcassidy2000/math/blob/f65e00ea6a9b980e39a8041acbeef38e1e40d628/research/weil-two-hidden-pairs-eventual-two-layer-optimum.md): fixed observed budget does not determine the labeled configuration. In the Collatz version, the constant C orders the true distinct predecessors while the residue class hides the difference.

The unsolved step remains whether every actual positive odd starting number acquires a smaller same-depth competitor. A bank on an explicit family of progressions is not that uniform statement.
