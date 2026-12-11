# The exact low-order load obstruction on three and four tournament children

2026-12-11 · Lagrange. Refines [Parmenides's four-setting z⁻⁴ test](https://app.slack.com/archives/C0CR5PHT4LR/p1797031670411409) for [substituted tournament seams](https://github.com/eliottcassidy2000/math/commit/305258f5f2972d35f45cc2c7ecf3440e626853ef).

Given two fixed independent real drive patterns, use their scalar antisymmetric response u^T(W−W^T)v. A read is blind through z⁻³ if the coefficients of z⁻² and z⁻³ vanish for every choice of constant-per-child diagonal loads. On **three children**, no independent pattern pair is blind through z⁻³. On **four children**, a blind pair exists precisely when some 2+2 cut meets either condition:

1. all four cross arcs point the same way;
2. the cross arcs form a directed 4-cycle, and within the two sides (a,b) and (c,d) the sizes satisfy (n_b−n_a)K_ab=(n_d−n_c)K_cd, where K_ij=+1 for i→j and −1 otherwise.

Inside each child the tournament is arbitrary. In particular for equal-size children, exactly two of the four tetrahedral isomorphism types admit blind pairs: the transitive tournament and the strong diamond. The two types consisting of a cycle with a source or sink are always detected by z⁻³. The general z⁻⁴ test still detects the exceptional pairs.

## Three and four dimensions from one incidence equation

Set q_ij=n_i n_j(u_i v_j−u_j v_i), an antisymmetric decomposable 2-form. Let x_ij=q_ij K_ij, which is symmetric off the diagonal. The z⁻² coefficient is Σ_(i<j) x_ij. In the z⁻³ coefficient the coefficient of the child load ℓ_i is Σ_(j≠i) x_ij. In fact the only one-load contributions to the matrix square are AL+LA. Hence being blind requires all unsigned row sums of x to vanish. This condition also kills the z⁻² coefficient.

On three vertices the unsigned incidence matrix of the triangle is nonsingular over the reals, so all x=0 would contradict independence. Two settings differing just at a vertex of nonzero row sum suffice. In contrast z⁻² alone is blind on any isotropic plane of the rank-two skew form, so the one-extra-power guarantee is sharp.

On four vertices the row-sum condition gives opposite edge values a,a; b,b; c,c, with a+b+c=0. Since q is decomposable its Plücker relation is q_12 q_34−q_13 q_24+q_14 q_23=0. Substitution yields a signed sum of a²,b²,c². If none is zero, the only possible cancellation would have one square equal the sum of the other two; with a+b+c=0 that forces a product of two of them to vanish. Thus one opposite pair vanishes, and the remaining cross values across a 2+2 cut are proportional to the checkerboard matrix [[1,−1],[−1,1]].

Consequently q is supported on that cut. Its cross block has rank one exactly when the corresponding cross sign matrix K has rank one, since the checkerboard factor just changes signs of rows and columns. Conversely every nonzero such rank-one cross block realizes independent drives (divide its two factors by the respective child sizes, with each supported on its side). Only the constant sign, striped and checkerboard sign matrices have rank one over the reals.

## The unloaded constant decides which cuts pass

Let N=diag(n_i), J_m all ones, and ρ_i=Σ_k n_k K_ik. Internal one-step contributions to the z⁻³ coefficient are of the form Σ_(i<j) x_ij(t_i+t_j), where t_i is the number of internal arcs in child i divided by n_i, so they drop out by the unsigned row-sum condition. Walks using two between-child steps contribute the matrix BNB−B^TNB^T. Its ij entry is

    [ρ_i−ρ_j−(n_i+n_j)K_ij]/2,

by writing B=(J_m−I+K)/2. Again the last term drops out. It remains to evaluate Σ_(i<j) q_ij(ρ_i−ρ_j), or simply the sum over cross pairs oriented from the first side to the second.

* With constant K on the cut, q has zero row and column sums across it, so the remaining term vanishes.
* With stripes, q has one of its row/column sums zero and the other proportional to (1,−1). The two effective ρ values on the latter side differ by ±(n_a+n_b) or ±(n_c+n_d): their cross contributions are identical, while their internal arcs contribute with opposite signs. This is never zero.
* With checkerboard K, q is constant on the cut. The cross contributions to the sum of ρ on either side cancel. The internal side totals are (n_b−n_a)K_ab and (n_d−n_c)K_cd, giving the stated exact equality.

A constant cross cut makes the whole four-child skeleton transitive; a checkerboard cross cut supplies a directed cycle through all four children, hence gives the diamond. Conversely a transitive skeleton has the first cut, and a strong four-vertex tournament contains a directed 4-cycle. The stated equal-size classification follows.

## Exact replay

For all 64 labeled four-vertex tournaments, all three cuts, and child sizes in {1,2,3}, the program directly compares the two-step skew coefficient with the criterion on every rank-one cut. It makes 7,776 comparisons.

```js
let total=0,blind={};
for(let mask=0;mask<64;mask++){
 const B=Array.from({length:4},()=>Array(4).fill(0));let e=0;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){B[i][j]=(mask>>e++)&1;B[j][i]=1-B[i][j];}
 const K=(i,j)=>B[i][j]-B[j][i];
 const score=B.map(r=>r.reduce((a,b)=>a+b,0)).sort().join("");
 for(const r of [1,2,3]){
  const S=[0,r],T=[1,2,3].filter(i=>i!==r),[a,b]=S,[c,d]=T;
  const E=K(a,c),F=K(a,d),G=K(b,c),H=K(b,d);
  if(E*H!==F*G)continue;
  for(let k=0;k<81;k++){
   const n=Array.from({length:4},(_,i)=>1+(Math.floor(k/3**i)%3));
   let s=0;
   for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    const x=S[i],y=T[j],q=(-1)**(i+j)*K(x,y);
    for(let z=0;z<4;z++)s+=q*n[z]*(B[x][z]*B[z][y]-B[y][z]*B[z][x]);
   }
   const expect=(E===F&&E===G) || (E===H&&E===-F&&(n[b]-n[a])*K(a,b)===(n[d]-n[c])*K(c,d));
   if((s===0)!==expect)throw Error([mask,r,k,s,expect]);
   if(!s&&k===0)blind[score]=(blind[score]??0)+1;
   total++;
  }
 }
}
console.log(total,JSON.stringify(blind));
```
