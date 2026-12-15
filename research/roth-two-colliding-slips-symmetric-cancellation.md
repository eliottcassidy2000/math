# Two displaced roots can refund the Witt overlap charge

The [one-slip collision calculation](https://github.com/eliottcassidy2000/math/blob/5b7e2470a8af94829c7ac3417d0bca988370b050/research/roth-colliding-witt-branches-joint-versus-product-smith.md) fixes a residual root but displaces one lift. Two displaced lifts already admit cancellation of the leading charge. This is a scalar Smith calculation in the critical degree, not a statement about the full Roth terminal space.

Over S=Z/p^k, k≥3, put D=p^(k−1). In homogeneous degree D, require invariance under independent formal p-small shifts of x and y. Consider a literal product
```
  P(x,y)=x^(D−2)(x−a y)(x−b y),    a,b ∈ pS.
```
Every degree-D multiple is a scalar cP, since P is monic in x. The exact minimum scalar valuation is
```
h=max(0, k−1−v_p(a+b), k−1−v_p(2)−v_p(ab)).
```
Use v_p(0)=infinity, or cap at k when testing the formula. Indeed the only monomial indices are (D,0), (D−1,1), (D−2,2). Their respective shift-invariance coefficient thresholds are 0, k−1, and max(0,k−1−v_p(2)); for the third, v_p(D−2)=v_p(2) since k≥3. Test their coefficients 1, −(a+b), ab separately. This is exact, and the scalar module is p^hS. All individually imposed branch demands are insensitive to bringing the roots together, because p-small translations preserve the read. The literal product remembers the signed sum as well as the product of the two displacements.

For odd p, take a=p^e, b of the same order, with e≥1. When v_p(a+b)=e the charge is max(0,k−1−e). Taking b=−a improves it to max(0,k−1−2e). This is optimal among pairs with the same two orders, because the second coefficient cannot gain precision when both displacements have fixed finite orders and 2e<k. Both effects can already occur with distinct roots: p=5, k=3, e=1, same-side a=5,b=10 requires a factor of 5, while opposite a=5,b=−5 permits the unit scalar. At p=2 exact opposition also removes the first constraint and the second gets an extra digit from v_2(2).

Thus the first separation statistic of the product is not just its valuation multiset: one must keep the relative phase a+b. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision), [marked-grid translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), and [absolute-shtuka problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) organize the comparison. The [tetrahedral disclosure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cafc7b4dc1fbb77b28dc15a6bb666a74229b8d47/notes/tetrahedral-carry-disclosure-exact-dual-and-obstruction.md) is an independent example of retaining the coupling rather than the marginals, and [8](https://github.com/eliottcassidy2000/numerology/tree/main/8) is only an archive cue.
