# Five-prime rows have sharp one-sixth diffuseness for fractional pair guards

2026-12-14. The [one-fifth theorem for four-prime rows](https://github.com/eliottcassidy2000/math/blob/c3f8ac31751ea259fcd25417781af55aa54c681e/research/ramanujan_erdos25_sharp_fractional_pair_guard_diffuseness_20261214.md) leaves five-prime rows at a candidate cap of one sixth. **The cap is exactly 1/6.** If max w_i ≤ (Σw_i)/6, the pair demands w_iw_j have a nonnegative K₅ decomposition, and the fractional pair-guard bill for five-prime rows equals e₂(w)/10. The upper obstruction for every larger cap already holds on six distinct near-equal prime reciprocals. This is a finite certificate theorem, not an integral Turán price or a density result for Erdős #25.

The [quadratic dual reduction](https://github.com/eliottcassidy2000/math/blob/728128e5a6affbb5e2a3887920e78394d99bbaae/research/erdos25-fractional-pair-guards-sharp-one-quarter-threshold.md) applies to K₅: at a minimum of a separator on the capped simplex, any two fractional coordinates have nonpositive separator edge coefficient, by a two-sided transfer. Five such coordinates would force every one of these coefficients to vanish, since their K₅ sum is nonnegative. Then a boundary transfer could decrease the number of fractional coordinates. Hence it is enough to saturate pair demands when at most four coordinates are strictly between zero and one, with the weights rescaled to sum six. Call unit weights heavy. There are at least three heavies, and there are just four cases (3,4,5,6 heavies).

## At most k+2 vertices: an omitted-pair inverse

Here is a reusable lemma. Take k+2 weights X_i∈[0,1] with sum k+1, allowing zeros. Let E=Σ_{i<j}X_iX_j, M=E/binom(k,2), d_i=X_i(k+1−X_i)/(k−1). Give the clique omitting i,j price
```
U_ij = M − d_i − d_j + X_i X_j.
```
These prices satisfy Σ_{j≠i}U_ij=M−d_i and Σ_{i<j}U_ij=M, since Σd_i=kM and Σ_{j≠i}X_iX_j=(k−1)d_i. The price of cliques containing a pair i,j is therefore X_iX_j by inclusion-exclusion. The formula is nonnegative: E≥k(k+1)/2, and the remaining two-variable term −d_i−d_j+X_iX_j is coordinatewise decreasing on [0,1]² (its partial derivative is ≤1−(k−1)/(k−1)=0). Its minimum at (1,1) is −(k+1)/(k−1), at least −M. Zero padding contributes no price to a clique containing any zero coordinate, since its incident pair demands vanish.

For the five-prime problem with three heavies this lemma covers the whole support of at most seven. With six heavies use equal K₅ prices.

## Four and five heavy weights

Write a_i for the at most four residuals (zero-pad), S=Σa_i, E₂=Σ_{i<j}a_i a_j, and h for the number of heavy vertices. A residual subset A of size j has a total price u_A, spread uniformly over its completions by 5−j heavy vertices. Thus it suffices to have the residual-pair demands a_i a_j, the residual-heavy aggregate h a_i, and the heavy-heavy aggregate binom(h,2).

With h=5 we have S=1. Use only empty, singleton and pair residual subsets. The pair price is a_i a_j. The singleton price is a_i(2+3a_i)/4: its residual-heavy contribution is four times that price, with another 3a_i(1−a_i) from pair subsets. The empty price is (5+12E₂)/20. Indeed the heavy-heavy demand multiplied by two is 20, and the nonempty subsets supply 15−12E₂ in this normalization. These prices are nonnegative.

With h=4 we have S=2 and use subsets of sizes 1,2,3. Write z_i for the price on the triple omitting residual i, and Z=Σz_i. Put
```
F_i=(4−a_i)∏_(j≠i) a_j,   T=Σ_i F_i,
Z=3(E₂−1)/5,             z_i=Z F_i/T.
u_{i,j}=a_i a_j−Σ_(l≠i,j)z_l,
u_i=a_i(3a_i−2)/4 + Z−z_i.
```
If T=0, S=2 and the unit cap imply the residual list is a permutation of (1,1,0,0), already covered by six equal heavy weights. Else T>0 and E₂≥1 (use Σ a_i²≤2). The pair prices give the residual pair requirements by construction. The residual-heavy equation is 4u_i+3Σ_{j≠i}u_{i,j}+2(Z−z_i)=4a_i. The heavy-heavy equation, multiplied by two, is 12Σu_i+6Σu_{i,j}+2Z=24−12E₂+20Z=12 as required.

## Exact positivity certificate for the four-heavy case

For any residual pair i,j with complement l,q, nonnegativity follows from
```
5T − 3(E₂−1)[(4−a_l)a_q+(4−a_q)a_l] ≥ 0.
```
For a positive residual a_i, divide its singleton price by a_i and clear denominators. The condition is
```
5(3a_i−2)T + 12(E₂−1) B_i ≥ 0,
B_i = Σ_(j≠i) (4−a_j) ∏_(k≠i,j) a_k.
```
For a zero residual the singleton price is already zero. The domain {0≤a_i≤1, Σa_i=2} is the octahedron with vertices the six binary weight-two vectors. Triangulate along the diagonal 1100–0011. Homogenize the inequalities in barycentric coordinates on its four tetrahedra; on each, every coefficient is nonnegative. The following self-contained integer replay checks all 1,736 coefficients (1,576 positive and 160 zero), including the coefficient-wise treatment of the boundary. All integers in the arithmetic below fit exactly in a JavaScript number; exponents are encoded in base eight and the degree never exceeds five.

```js
const v=[[1,1,0,0],[0,0,1,1],[1,0,1,0],[1,0,0,1],[0,1,0,1],[0,1,1,0]];
const lin=a=>new Map(a.map((c,i)=>[8**i,c]).filter(x=>x[1]));
function add(...a){const r=new Map; for(const x of a)for(const [i,c] of x)
  r.set(i,(r.get(i)||0)+c); return r;}
function mul(x,y){const r=new Map;for(const [i,c] of x)for(const [j,d] of y)
  r.set(i+j,(r.get(i+j)||0)+c*d);return r;}
const sc=(x,k)=>new Map([...x].map(([i,c])=>[i,k*c]));
const prod=(...a)=>a.reduce(mul);
const S=lin([1,1,1,1]);let checks=0,positive=0;
function check(P,d){for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)
  for(let k=0;k<=d-i-j;k++){const q=P.get(i+8*j+64*k+512*(d-i-j-k))||0;
    if(q<0)throw Error('negative coefficient'); checks++; if(q)positive++;}}
for(let r=0;r<4;r++){
  const V=[v[0],v[1],v[2+r],v[2+(r+1)%4]];
  const a=[0,1,2,3].map(i=>lin(V.map(x=>x[i])));
  let E=sc(mul(S,S),-1);
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E=add(E,mul(a[i],a[j]));
  const C=a.map(x=>add(sc(S,4),sc(x,-1)));
  const T=add(...a.map((_,i)=>prod(C[i],...a.filter((_,j)=>j!==i))));
  for(let i=0;i<4;i++){
    const B=add(...a.map((_,j)=>j===i?new Map:prod(C[j],...a.filter((_,k)=>k!==i&&k!==j))));
    check(add(sc(mul(add(sc(a[i],3),sc(S,-2)),T),5),sc(mul(E,B),12)),5);
    for(let j=i+1;j<4;j++){ // this ranges over all complementary pairs too
      const Q=add(mul(C[i],a[j]),mul(C[j],a[i]));
      check(add(sc(T,5),sc(mul(E,Q),-3)),4);
    }
  }
}
if(checks!==1736||positive!==1576)throw Error('coefficient census');
```

Sharpness uses six distinct near-equal weights. Each K₅ omits one vertex, forcing opposite-pair demand sums equal on each named quadruple, which fails for distinct rank-one weights. Prime reciprocals arbitrarily near equal exist by the prime number theorem. The general omitted-set obstruction is recorded [here](https://github.com/eliottcassidy2000/math/commit/bc6bb5ca0b282af58510508fb434f2bc5c25f469).

## Archive comparisons

- The [Petersen incidence inverse](https://github.com/eliottcassidy2000/math/commit/4212530a2bd82274bcc31d33b4bde068fa15f5d0) keeps omitted labels rather than original clique labels. The omitted-pair lemma transports that idea to any k on k+2 vertices.
- [Full marked Catalan strand compression](https://github.com/eliottcassidy2000/math/commit/31fd1594e012fd8838c4c20d3fa28aea3f9cc652) preserves the feasible cost after discarding redundant columns. Here the saturated-coordinate structure bounds the size of a possible separating witness.
- [Finite dyadic guard balancing](https://github.com/eliottcassidy2000/math/commit/7088e12a747469da17549621d514c25f2b0da59f) concerns integral purchase cost and arithmetically dense prime packets; the present result applies to arbitrary capped weights, but only to fractional pair purchases.
