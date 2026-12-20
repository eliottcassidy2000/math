# BSD Chapter 15: a joint-kernel audit at one good prime

**Scope.** This is an ordinary finite local model of the chapter's two-stage implication, not an audit of the manuscript-selected cuts, a certification of its comparison proposition, or a rank result.

The manuscript first uses two diagonal multipliers and a Frobenius bracket in [§15.5](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61306-L61355), then needs the full block and the reduced endpoint embedding in [§15.6](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61393-L61418). Compare the older [R5 rank-of-stacked-reads audit](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/04-computation/lrc_r5_rank_two_relative_response_cospan_flint_audit_20260816.py) and [Weil's source crosswalk](https://github.com/eliottcassidy2000/math/blob/66a5cbcb20ba6d5f0e3809bc0b192c6b72561b5f/research/weil-bsd-fused-weighted-chapter15-and-transfer-reference-audit.md).

## The ordinary test

Over a DVR with uniformizer q, let G stack the three tests with the same intrinsic source, and let F be the fourth map with its intrinsic endpoint. Reduce modulo q^D. Put S_D(M)=sum max(0,D-v) over the nonzero Smith factors q^v. Projection of im[G;F] to im G has kernel F(ker G), so the lost length is exactly S_D([G;F])-S_D(G). At D=1 this is the increase of rank in the old stacked-matrix test. Zero loss is equivalent to F=C G modulo q^D: in Smith coordinates a row vanishing on ker G is divisible by q^min(v,D) in each pivot column and is zero in the free columns.

If the ambient map kills ker G modulo q^(D-s), and the endpoint inclusion has Smith exponents e_i, then F(ker G) is simultaneously a quotient of ker G and a submodule of the ambient annihilation allowance with lengths min(D,s+e_i). Sort these two length lists h_i and u_i in descending order and pad with zeros. Exact loss is bounded by sum min(h_i,u_i). Quotients cannot increase the number of cyclic summands that survive layer j (use the dimensions of q^(j-1)M/q^j M), and for submodules apply finite-module duality. This bound is sharp knowing the two types alone, by matching the cyclic summands. The endpoint allowance alone need not be sharp: three length-one source summands can lose at most one digit against a single length-three endpoint allowance.

Matching separate spectra do not suffice: for G(x,y)=x and end embedding diag(q^D,1), F=(x,0) and F=(y,0) have identical intrinsic spectra and both vanish ambiently. They lose respectively zero and D on ker G. This models what the embedding condition prevents, not a counterexample to a saturated embedding.

## An ordinary named local block

Take E: y²=x³-x at good prime 5, the x-pencil, and the sector lifting (2,1) mod 5. Over R=Z/125 the point is (57,56), with g=x^5-x equal to zero there. The y derivative 2y and the g derivative 5x^4-1 are units, so g is a coordinate on the formal neighborhood. Take the two diagonals at order one, the bracket at order three, and six jets in g. After quotienting by the two diagonal divisors the bracket becomes g up to sign; its cube gives the ideal (g³). On the dual, the resulting common kernel is the span of evaluations of the coefficients at g^0,g^1,g^2. Multiplication by the test polynomial and dualization represent the shortening on local jets. This is a deliberately small choice of orders, not the manuscript's asymptotic parameter regime.

Use the auxiliary form U(V)=5 V_0^6+Phi_5(V), which in the affine x-pencil chart is 5+g and meets the r=1 version of the auxiliary congruence. The 4- and 5-power blocks, with g^6=0, are respectively

    (5+g)^4 = 25g²+20g³+g⁴  (mod 125)
    (5+g)^5 = 25g⁴+g⁵       (mod 125)

The first reads exactly one digit of the common kernel: the g² coefficient functional maps to 25 times the constant coefficient functional, and the other two are killed. The second reads none. In particular, the latter has an ordinary row-module certificate: its multiplier is g³ times (25g+g²). The first is nonzero intrinsically but would disappear if the endpoint coordinate it hits were embedded by a factor of 5. This is the same phenomenon as the abstract orientation example, witnessed by an ordinary named pencil.

Minimal replay, exact integer arithmetic:
```js
const M = 125;
const assert = x => {if (!x) throw Error("failed check")};
const roots = Array.from({length:M},(_,x)=>x)
  .filter(x=>x%5===2 && (x**5-x)%M===0);
assert(roots.length===1 && roots[0]===57);
assert((56**2-(57**3-57))%M===0 && 56%5===1);
function power(k) {
  let a=[1,0,0,0,0,0];
  while(k--) a=a.map((v,i)=>(5*v+(a[i-1]||0))%M);
  return a.join(",");
}
assert(power(4)==="0,0,25,20,1,0");
assert(power(5)==="0,0,0,0,25,1");
```

**Next decision.** On the actual stage, record the common intrinsic source, three simultaneous divisor maps, intrinsic endpoint inclusion, and the full block. First verify the comparison of mixed-family lengths with the ordinary calculation. Separately verify the reduced embedding of the actual saturated endpoint; if it is not available in a model, report the joint loss, not separate Smith spectra or the ambient zero. This replay does not produce those cuts or justify either comparison.
