# A marked tournament pair whose lost modular clock is recovered by one division

**Result.** The Boolean inclusion board, realized by two Hamilton-spine-marked tournament tilings, has a polynomial, unimodular change of basis taking its divided time difference to the one-step inclusion board. It works on **every order-convex selection of addresses**, not just on the whole cube. On the full cube this gives the exact Smith factors of every power at every integer time, and the exact modular Jordan blocks even when naïve sampling gives the identity.

The prompt is [Eliott's tournament–matrix dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319). The inspiration is [the renormalized endpoint reader](https://app.slack.com/archives/C0CR5PHT4LR/p1797046102347959), [the sampled alias audit](https://app.slack.com/archives/C0CR5PHT4LR/p1797046110888099), [the first-order peel defect](https://app.slack.com/archives/C0CR5PHT4LR/p1797046160989419) and [the marked valuation lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797046160795569). The construction is finite and algebraic, not a result on those analytic flows. It brings back the [weighted Boolean-zeta/Nim board](https://github.com/eliottcassidy2000/math/commit/59d8fc42c44347ac39d0a301d898ba6893970fef) and uses the [paired zero-seam chart](./hardy_paired_tiling_interval_completion_20261212.md). The local-prime view is analogous to the [signed wedge census](https://app.slack.com/archives/C0CR5PHT4LR/p1797046102855069), but computes no signed-wedge factors.

## Board and integral transport

Index the board by subsets of [d], in decreasing order of cardinality, breaking ties by any fixed rule. The board B has entry 1 at row S, column T exactly when T is a proper subset of S. Thus it is strictly upper triangular. Apply the paired chart on N=2^d+1 vertices: the first spine uses exactly these chord bits, the second has zero strict-lower bits. The identity is a separate seam. Set
\[
  (Z_t)_{S,T}=[T\subseteq S]\, t^{|S-T|},\qquad
  D_t=(Z_t-I)/t .
\]
Here D is a polynomial matrix, including at t=0; D_0=U, the cover-relation board. In particular Z_1=I+B and Z_t=Z_1^t for integer t (including negative t). Only the support and the two marked spines encode the board; the time variable is a weight, not an extra unmarked tournament feature.

In \(A=\mathbb Z[t][x_1,\ldots,x_d]/(x_1^2,\ldots,x_d^2)\), address T is the monomial \(x_T\). The action of Z_t is multiplication by \(\prod_i(1+t x_i)\). Each factor satisfies the additive law, so \(Z_sZ_t=Z_{s+t}\). The substitution
\[
  Q_t:x_i\longmapsto x_i\prod_{j<i}(1+t x_j)
\]
is an algebra automorphism: the assigned images square to zero and its linear matrix is unitriangular by degree. The telescoping product gives
\[
 \sum_i Q_t(x_i)=\frac{\prod_i(1+t x_i)-1}{t}.
\]
Consequently \(D_t Q_t=Q_t U\), with no denominators in Q_t. This even works with independently weighted generators: replace \(x_i\) in the product and the sum by \(c_i x_i\), and use \(Q_t(x_i)=x_i\prod_{j<i}(1+t c_j x_j)\).

Setting the last variable to zero intertwines both flows and both changes of basis. Thus the gauges are coherent on the projective tower. For example the normalized operators at t and pt are intertwined by \(Q_{pt}Q_t^{-1}\); successive changes telescope exactly. This is a finite dilation comparison, not a Frobenius descent construction on a global object or an absolute shtuka.

## Exact loss and recovery modulo prime powers

If d≥1 and \(v_p(t)=a\ge1\), then raw Z_t is the identity mod \(p^a\). The *first* lift that sees the operator is mod \(p^{a+1}\), because every cover entry is exactly t. Divide the observed defect by \(p^a\). Mod p this is \((t/p^a)U\), so it recovers every Jordan block up to the recorded nonzero scalar. All powers of this normalized operator have the same ranks as U's powers. At full precision the same statement is integral: writing \(t=p^a u\), the valuations of the nonzero Smith factors of \((Z_t-I)^r\) are exactly ar plus those of \(U^r\). For all \(p\nmid t\), raw sampling already sees the same Jordan sizes; if \(p\mid t\), every raw block collapses to size one.

For explicit factors, \(U^r\) sends level a to level b=a+r and is r! times the inclusion matrix there: each interval has r! saturated chains. For each \(0\le a\le d-r\) put \((\ell,h)=(a,b)\) if \(a+b\le d\), and \((\ell,h)=(d-b,d-a)\) otherwise, by complementing and transposing. [Wilson's integral diagonal-form theorem](https://doi.org/10.1016/S0195-6698(13)80046-7) gives the diagonal entries
\[
 r!\binom{h-j}{\ell-j}\quad\text{with multiplicity}\quad
 \binom dj-\binom d{j-1},\qquad 0\le j\le\ell .
\]
List these across levels, then sort the valuations separately at each prime to get the Smith valuations. Equivalently, for rank mod p count just the entries prime to p. For r≥1 the number of normalized Jordan blocks of exact size r is \(R_{r-1}-2R_r+R_{r+1}\), with R_i the rank of \(U^i\), including \(R_0=2^d\). In fact the largest block has length exactly \(\min(p,d+1)\): the cover power is zero when r>d or p divides r!, but an entry r! survives whenever \(r\le d\) and \(r<p\). This fits the usual [modular Jordan tensor framework](https://arxiv.org/abs/1401.2748), since \(Z_1\) is a tensor power of the length-two block.

## The exact scope of restriction, including the Frankl obstruction

The statement survives every order-convex selection C of subsets. Realize its monomial module as \(I_J/I_{J\setminus C}\), where J is the upward closure of C and \(I_F\) is spanned by the monomials on F. Here \(J\setminus C\) is upward closed: if \(X\in J\setminus C\) lies below \(Y\in C\), there is \(Z\in C\) with \(Z\subseteq X\subseteq Y\), contrary to convexity. Multiplication and Q_t preserve the two ideals. So the same conjugacy holds on the subquotient, with literal restricted entries of U and Z_t. Rankings in the full-cube formula must now be replaced by the ranks of the restricted matrices.

In the other direction, the raw restriction has the additive law over the integers **only if** C is order-convex. Already \(Z_1^2=Z_2\) fails at the endpoints of any interval with a missing address: the left entry counts addresses in the retained interval and the right entry is the total number of addresses. For instance C consisting only of the empty set and {1,2} is union-closed, but its divided difference is t times the sole off-diagonal elementary matrix and at t=0 it is zero. Thus one may not use this full-cube transport on an arbitrary Frankl projected fiber merely because it is union-closed. The gap \((Z_2-Z_1^2)_{S,T}\) counts the *exact number* of missing intermediate addresses. It can be read before deciding where a cap/projection argument admits the simpler clock; this is not yet an exclusion of size 161.

## Replay

These checks compare the explicit change of basis to literal multiplication for 42 full cubes, compare Wilson's formula to direct local elimination for 672 power profiles mod \(p^4\), and check 300 restricted transports (every nonempty convex selection of the three-cube at three times). The replay uses ascending mask order rather than the reversed marked layout; simultaneous permutation does not change these identities.

```js
const pc = n => { let k=0; while(n){ n &= n-1; k++; } return k; };
const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return z;};
const vp=(x,p,e)=>{if(!x)return e;let j=0;while(j<e&&x%p===0){x/=p;j++;}return j;};
const mat=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const mul=(A,B,mod=0)=>mat(A.length,(i,j)=>{let z=A[i].reduce((v,w,k)=>v+w*B[k][j],0);return mod?z%mod:z;});
const mod=(a,q)=>(a%q+q)%q;
function valuations(M,p,e){
  const q=p**e,n=M.length,B=M.map(row=>row.map(a=>mod(a,q))),out=[];
  for(let k=0;k<n;k++){
    let a=k,b=k,h=e;
    for(let i=k;i<n;i++) for(let j=k;j<n;j++){
      const g=vp(B[i][j],p,e);
      if(g<h){h=g;a=i;b=j;}
    }
    if(h===e)break;
    [B[k],B[a]]=[B[a],B[k]];
    for(const row of B)[row[k],row[b]]=[row[b],row[k]];
    out.push(h);
    const s=p**h,m=q/s,u=B[k][k]/s;
    let inv=1;while(u*inv%m!==1)inv++;
    for(let i=k+1;i<n;i++){
      const z=(B[i][k]/s)*inv%m;
      for(let j=k+1;j<n;j++)B[i][j]=mod(B[i][j]-z*B[k][j],q);
      B[i][k]=0;
    }
  }
  return out;
}
let transports=0,profiles=0;
for(let d=0;d<=6;d++) for(const t of [-3,-1,0,1,2,5]){
  const n=1<<d,U=mat(n,(S,T)=>(T&S)===T&&pc(S^T)===1?1:0);
  const D=mat(n,(S,T)=>(S&T)===T&&S!==T?t**(pc(S^T)-1):0);
  const Q=mat(n,(S,T)=>{
    if((S&T)!==T)return 0;
    let z=1;
    for(let j=0;j<d;j++)if(((S^T)>>j)&1)z*=t*pc(T>>(j+1));
    return z;
  });
  if(JSON.stringify(mul(D,Q))!==JSON.stringify(mul(Q,U)))throw Error([d,t]);
  transports++;
  for(const p of [2,3,5,7]){
    const e=4,q=p**e;
    let P=mat(n,(i,j)=>i===j?1:0),rFact=1;
    for(let r=1;r<=d+1;r++){
      P=mul(P,D.map(row=>row.map(a=>mod(a,q))),q);rFact*=r;
      const expected=[];
      for(let a=0;a<=d-r;a++){
        let b=a+r,l=a+a+r<=d?a:d-b,u=l+r;
        for(let j=0;j<=l;j++){
          const h=vp(rFact*C(u-j,l-j),p,e);
          if(h<e)for(let k=C(d,j)-C(d,j-1);k>0;k--)expected.push(h);
        }
      }
      expected.sort((x,y)=>x-y);
      if(String(valuations(P,p,e))!==String(expected)) throw Error([d,t,p,r]);
      profiles++;
    }
  }
}
console.log({transports,profiles});
let convex=0;
for(let mask=0;mask<256;mask++){
  const F=Array.from({length:8},(_,j)=>j).filter(j=>(mask>>j)&1);
  if(!F.length||!F.every(S=>F.every(T=>(S&T)!==T||
     Array.from({length:8},(_,B)=>B).every(B=>(S&B)!==B||(B&T)!==T||F.includes(B))))) continue;
  for(const t of [-3,1,2]){
    const n=F.length,U=mat(n,(i,j)=>(F[i]&F[j])===F[j]&&pc(F[i]^F[j])===1?1:0);
    const D=mat(n,(i,j)=>(F[i]&F[j])===F[j]&&i!==j?t**(pc(F[i]^F[j])-1):0);
    const Q=mat(n,(i,j)=>{
      if((F[i]&F[j])!==F[j])return 0;let z=1;
      for(let k=0;k<3;k++)if(((F[i]^F[j])>>k)&1)z*=t*pc(F[j]>>(k+1));
      return z;
    });
    if(JSON.stringify(mul(D,Q))!==JSON.stringify(mul(Q,U)))throw Error([F,t]);
    convex++;
  }
}
console.log({convex});
```
