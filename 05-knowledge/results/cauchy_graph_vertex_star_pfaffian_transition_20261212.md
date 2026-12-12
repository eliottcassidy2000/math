# Adding one tournament vertex: a uniform polynomial quotient

The [unconditional factor law](cauchy_graph_pfaffian_polynomial_frobenius_factor_law_20261212.md), also obtained by [Euler](https://github.com/eliottcassidy2000/math/commit/efb5765c4b76ae973bc866496e745e78e2fc0b71), does not give a transition after fixing the whole old graph. The following deterministic description does. It also works for every characteristic-two field, as in [Fermat's palette extension](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b).

Let B be a fixed alternating adjacency on n labeled vertices over F_q, q a power of two, and append a uniformly random column x of n incident edge colors (and its transpose). Write ε=n mod 2 and let P_B be the monic polynomial such that det(XI−B)=X^ε P_B². Let c be the all-ones vector and M the monic generator of the annihilator of c under B. Equivalently, M is the first dependence in the [marked walk matrix](https://doi.org/10.1007/s10801-021-01065-3) with columns c,Bc,B²c,…. Put r=deg M.

**Transition.** The polynomial of the enlarged graph is exactly

    P_new = D U,    D = X^ε P_B / M,

where U is uniform monic of degree r. In particular D is a polynomial, every outcome in the support has exactly q^(n−r) preimage columns, and D is the gcd of the whole star family. The support has q^r distinct polynomials, regardless of how many columns produce isomorphic graphs.

For a binary tournament, take a fixed reference of order n+1; the old n-vertex mask is fixed, and the new orientations give the free incident bits. This is a transition on marked labeled tournaments and a statement about their Frobenius orbit polynomials. It does not identify unlabeled tournament classes nor construct an absolute shtuka.

## Proof by the individual vertex-deletion polynomials

Let R=(XI−B)⁻¹. If the ith vertex is deleted, write P_i for the resulting half-characteristic polynomial. The diagonal cofactor identity gives

    R_ii = X^(1−2ε) (P_i/P_B)².

Every odd power of B has zero diagonal because the quadratic value of B^(2j+1) is the quadratic value of B on B^j v. For the even powers, (B^(2j))_ii is the square of (B^j c)_i, by symmetry and characteristic two. Comparing the formal resolvent series at infinity and using injectivity of squaring gives

    P_i/P_B = X^ε (R c)_i.

By the determinant of the bordered matrix, and cancellation of the off-diagonal quadratic terms in x, the enlarged polynomial is

    P_new = X^ε P_B + Σ_i x_i P_i
          = X^ε P_B (1 + xᵀ R c).

The scalar transfer functions xᵀ R c are exactly all fractions Q/M with deg Q<r. To see this, the recurrence M(B)c=0 makes M a common denominator. The first r Laurent coefficients of xᵀ R c are its pairings with the independent columns c through B^(r−1)c. Those coefficients can therefore be chosen arbitrarily, and for a fixed monic M they determine Q by triangular substitution. In particular the numerator can equal 1, so X^ε P_B/M is a polynomial: it is the difference of two actual output polynomials. Finally M+Q runs over all monic polynomials of degree r with equal multiplicity. Their gcd is 1, since the support contains two numerators that differ by 1.

## Consequences and a three-vertex control

- Exactly the factors of D persist in every star choice, with their minimum forced multiplicities. For a fixed monic irreducible f of degree d, the conditional excess valuation above v_f(D) has tail q^(−jd) when jd≤r and zero thereafter. For distinct primes the joint tail is q to the negative sum of prescribed powers times degrees, if that sum fits in r, and otherwise zero. This is ordinary monic divisibility of U.
- For n≥1, r≥1. A single irreducible outcome is possible if and only if D=1. Its exact conditional probability is I_q(r)/q^r, where I_q(r) is the monic irreducible count. No matrix semisimplicity assumption is required.
- Over F₂, the empty graph on three vertices and the two-edge star both have P_B=X. The first has M=X and keeps D=X; it reaches only X² and X(X+1). The two-edge star has M=X², hence D=1; it reaches all four monic quadratics, including X²+X+1. This is a literal counterexample to deriving the transition for a fixed old graph from P_B alone.

## How often the whole output polynomial is free

For a uniform old core, there is an exact mass for D=1. Write m=floor(n/2) and C_j=∏_{i=1}^j(1−q^(−2i)). For positive even n=2m it is C_(m−1); for odd n=2m+1 it is C_m (including n=1). On this event P_B is itself uniform monic of degree m.

Here is the cancellation behind the mass. Use the symplectic reduction and paired primary centralizers in the [factor-law proof](cauchy_graph_pfaffian_polynomial_frobenius_factor_law_20261212.md), over F_q. The all-ones annihilator M is the core-mark annihilator at even order, and X times it at odd order, by the rank-one cyclic-space identity. Thus D=1 exactly when the mark hits the full half-characteristic polynomial. This requires each f-primary of exponent e to have just one pair of length-e chains. The local centralizer for that shape is q^(3e deg f)(1−q^(−2 deg f)), and a free uniform mark has full primary height with probability 1−q^(−2 deg f). These factors cancel. At even order condition the uniform mark to be nonzero by dividing by 1−q^(−2m); at odd order it remains unrestricted. Consequently the joint mass of D=1 and any specified monic P_B is q^(−m) C_m/(1−q^(−2m)) in even order and q^(−m) C_m in odd order. Summing over P_B yields the stated rates. This also recovers the unconditioned irreducible probability in the enlarged graph without summing its primary shapes.

## Replay

The code independently computes matching-parity coefficients on each induced subset and compares the exact histogram of incident extensions against the marked formula, for every binary core through six vertices. It checks 2,131,018 ordered extensions in total.

```js
const pop=x=>{let r=0;while(x){r^=1;x&=x-1;}return r;};
const app=(B,x)=>B.reduce((z,y,i)=>z|(pop(x&y)<<i),0);
function mark(B){
 const n=B.length,V=Array(n).fill(0),F=V.slice();let x=(1<<n)-1;
 for(let j=0;j<=n;j++){
  let f=1<<j,y=x;
  while(y){let h=31-Math.clz32(y);if(!V[h]){V[h]=y;F[h]=f;break;}y^=V[h];f^=F[h];}
  if(!y)return f;
  x=app(B,x);
 }
}
function pf(B){
 const n=B.length,dp=Array(1<<n).fill(0);dp[0]=1;
 for(let U=1;U<dp.length;U++){
  const bit=U&-U,v=31-Math.clz32(bit),W=U^bit;
  let p=dp[W];
  for(let N=B[v]&W;N;N&=N-1)p^=dp[W^(N&-N)]<<1;
  dp[U]=p;
 }
 let p=0;for(let i=0,m=n>>1;i<=m;i++)p|=(dp.at(-1)>>i&1)<<(m-i);
 return p;
}
function mul(x,y){let z=0;for(;y;y>>=1,x<<=1)if(y&1)z^=x;return z;}
function div(x,y){let z=0,d=31-Math.clz32(y);while(x){let k=31-Math.clz32(x)-d;if(k<0)throw Error('division');z^=1<<k;x^=y<<k;}return z;}
let cases=0;
for(let n=1;n<=6;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const seen=new Map();let collision;
 for(let g=0;g<(1<<edges.length);g++){
  const B=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(g>>k&1){B[i]|=1<<j;B[j]|=1<<i;}});
  const p=pf(B),M=mark(B),D=div(p<<(n%2),M),r=31-Math.clz32(M),counts=new Map();
  const T=B.concat(0);
  for(let x=0;x<(1<<n);x++){
   T[n]=x;for(let i=0;i<n;i++)T[i]=B[i]|((x>>i&1)<<n);
   let z=pf(T);counts.set(z,(counts.get(z)||0)+1);cases++;
  }
  if(counts.size!==1<<r)throw Error('dimension');
  for(let q=0;q<(1<<r);q++)if(counts.get(mul(D,M^q))!==1<<(n-r))throw Error([n,g,q]);
  if(!collision&&seen.has(p)&&seen.get(p)[1]!==M)collision=[seen.get(p),[g,M],[...edges],p];
  if(!seen.has(p))seen.set(p,[g,M]);
 }
 console.log(n,cases,collision);
}
```
