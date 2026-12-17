# Reverse wild-jet transport factors by distinct length tiers

Complement [Hardy's branch-ordered Newton solve](https://github.com/eliottcassidy2000/math/blob/15e96371b792f223b5d799cde58bd6388f684674/research/hardy-project03-ragged-branch-newton-reverse.md) and [Lagrange's target-grade carry pruning](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75fcc14a51619681a90839d148172fa23bf58551/research/project03-wild-jet-higher-digit-carry-pruning.md) by factoring the exact inverse with a nilpotent inter-tier operator. Its chain length is controlled by the number of **distinct** branch lengths, not by the largest jet degree. The carried coefficient is a remainder in the root variable, so the transport identifies exactly which branch subset is active.

Let the marked branch values be ξ_i=α_i^ℓ, with pairwise distinct residues; scale the local coordinate by the unit β as before and write z(t)=(1+t)^(ℓ/d). Let N_a be the (a+1)-st largest branch length, so coefficient a is kept through t-degree N_a−1. Let Q_n(x)=∏_(i:m_i>n)(x−ξ_i); the degree is c_n. In split jet coordinates, use the integral grade-wise interpolation which writes the target as polynomials of degree <c_n evaluated at the active ξ_i. The input coefficient in slot a is a truncated series C_a(t); the physical monomial factor at branch i is ξ_i^a z(t)^a.

**Factorization.** Let D be diagonal in a, with
`(DC)_a = [z^a C_a]_(<N_a)`.
For truncated F in these slots define E by taking the tail at degrees n≥N_a of
`z^a [z^(−a) F_a]_(<N_a)`
and multiplying its coefficient at n by the polynomial remainder of x^a modulo Q_n. Add the resulting polynomials in their retained slots. Then the marked evaluation map is exactly **G=(1+E)D**, with split jet coordinates as above. Indeed each low coefficient already fits in the active polynomial degree and is copied unchanged by D. At every higher coefficient, interpolation on active roots is exactly reduction modulo Q_n, which is the indicated E. Remainder coefficients are integral. A term of E from input slot a to output slot b at grade n requires n≥N_a but n<N_b. It therefore strictly raises the slot length. If there are k distinct lengths,
`G^(-1) = D^(-1)(1 − E + E² − ... + (−E)^(k−1))`
and E^k=0. This inverse works for all ragged lengths. Only the small constant Vandermonde changes at a length boundary. The finite sum can be computed from longest-tier outputs or by one propagation from each shorter tier; the argument does not give a fast p-adic huge-gap oracle by itself.

**Full budget when the longest length is tied.** If at least two branches share the longest length H+1, slot a=1 is available through degree H. On the integral split target f_i(t)=ξ_i, take just C₁=[z^(-1)]_(≤H) and all other slots zero. This evaluates to the target at every branch (including the shorter ones) and is the unique inverse. Its last coefficient has valuation −W(H) in the wild case, attaining Hardy's upper bound for the full reverse comparison. Thus a reverse discount needs a **unique** long branch, though uniqueness alone is not sufficient.

**Marked two-jump fixture.** Work over the unramified quadratic extension of Z₃ containing i²=−1. Take d=12, ℓ=1, roots 1,−1,i, with the longest length 5 at root 1. Give the other roots lengths 3 and 1. Put F₂=1 and all other F=0. The first spill into slot 1 is
`(ξ_long+ξ_middle)[z²−1]_(<3)`,
because that sum is the linear coefficient of the remainder of x² at the two active roots. The next spill into slot 0 equals the tail of z times the degree-<3 truncation of z−z^(-1), multiplied by ξ_long(ξ_long+ξ_middle). Thus **E² is zero on this input if the middle root is −1, but nonzero if the middle root is i**. In the latter case its grade-4 coefficient has valuation −5: with q=1/12 it is the unit 1+i times (2q binom(q,3)−q binom(q,2)). The first summand has valuation −5 and the other −3. The same multiset of roots and lengths can therefore have different named higher-tier transfers; this does not by itself show a difference of the largest inverse denominator.

## Exact rational replay over Q(i)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function R(a,b=1n){if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>R(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>R(a*c,b*d);
const div=(x,[a,b])=>mul(x,R(b,a));
const z=()=>[0n,1n],one=()=>[1n,1n];
const vp=(a,p)=>{if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n};
const val=([a,b],p)=>vp(a,p)-vp(b,p);
function C(A,B,n){let v=one();for(let i=0;i<n;i++)v=mul(v,R(A-B*BigInt(i),B*BigInt(i+1)));return v}

const T=(a=0,b=0)=>[R(BigInt(a)),R(BigInt(b))];
const gadd=([a,b],[c,d])=>[add(a,c),add(b,d)];
const gneg=([a,b])=>[neg(a),neg(b)];
const gmul=([a,b],[c,d])=>[add(mul(a,c),neg(mul(b,d))),add(mul(a,d),mul(b,c))];
const gdiv=(w,[a,b])=>{let den=add(mul(a,a),mul(b,b));return gmul(w,[div(a,den),neg(div(b,den))])};
const gval=(v,p=3n)=>Math.min(...v.map(x=>val(x,p)));
function mat(roots,len,d=12,l=1){
 const cells=[];for(let j=0;j<Math.max(...len);j++) {
  const active=len.map((m,i)=>j<m?[i,j]:null).filter(Boolean);
  cells.push(...active);
 }
 const cols=[];for(let j=0;j<Math.max(...len);j++)for(let a=0;a<len.filter(m=>m>j).length;a++)cols.push([j,a]);
 function pow(z,n){let x=T(1);for(let i=0;i<n;i++)x=gmul(x,z);return x;}
 return cells.map(([i,n])=>cols.map(([j,a])=>n<j?T():gmul(pow(roots[i],l*a),[C(BigInt(l*a),BigInt(d),n-j),R(0n)])));
}
function invG(A){
 const n=A.length,B=A.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>T(+(i===j)))]);
 for(let j=0;j<n;j++){
  const i=B.findIndex((r,i)=>i>=j&&gval(r[j])<Infinity);
  if(i<0)throw Error('singular');[B[i],B[j]]=[B[j],B[i]];
  const u=B[j][j];B[j]=B[j].map(x=>gdiv(x,u));
  for(let k=0;k<n;k++)if(k!==j){const u=B[k][j];B[k]=B[k].map((x,q)=>gadd(x,gneg(gmul(u,B[j][q]))));}
 }
 return B.map(r=>r.slice(n));
}
function smith(A){
 const B=A.map(r=>r.slice()),n=B.length,v=[];
 for(let t=0;t<n;t++){
  let u=Infinity,i=-1,j=-1;
  for(let r=t;r<n;r++)for(let c=t;c<n;c++){let z=gval(B[r][c]);if(z<u){u=z;i=r;j=c}}
  if(i<0)throw Error('singular');
  v.push(u);[B[i],B[t]]=[B[t],B[i]];for(const r of B)[r[j],r[t]]=[r[t],r[j]];
  for(let i=t+1;i<n;i++)if(gval(B[i][t])<Infinity){const k=gdiv(B[i][t],B[t][t]);for(let j=t;j<n;j++)B[i][j]=gadd(B[i][j],gneg(gmul(k,B[t][j])));}
 }
 return v;
}
function price(A){return Math.max(0,...A.flat().map(x=>-gval(x)))}
const roots=[T(1),T(-1),T(0,1)];
function tier(roots,len,h,l=1){
 const max=Math.max(...len),c=roots.length, B=[];
 function mult(a,b,n){let y=T();for(let i=0;i<=n;i++)if(i<a.length&&n-i<b.length)y=gadd(y,gmul(a[i],b[n-i]));return y;}
 function powers(z,n){let x=T(1);for(let i=0;i<n;i++)x=gmul(x,z);return x;}
 const info=Array.from({length:max},(_,n)=>{
  const active=len.map((x,i)=>x>n?i:-1).filter(x=>x>=0);
  const V=active.map(i=>Array.from({length:c},(_,b)=>powers(roots[i],l*b)));
  return {active,Vlocal:invG(V.map(a=>a.slice(0,active.length))),V};
 });
 const deg=Array.from({length:c},(_,a)=>len.filter(x=>x>0).sort((a,b)=>b-a)[a]);
 const coeff=a=>Array.from({length:max},(_,n)=>[C(BigInt(a*l),BigInt(h),n),R(0n)]);
 const S=Array.from({length:c},(_,a)=>coeff(a)),T0=Array.from({length:c},(_,a)=>coeff(-a));
 const entries=[];
 for(let n=0;n<max;n++)for(const i of info[n].active)entries.push([n,i]);
 function prod(A,x){return A.map(row=>row.reduce((v,a,j)=>gadd(v,gmul(a,x[j])),T()));}
 function E(f){
 const z=f.map(x=>x.map(()=>T()));
 for(let a=0;a<c;a++){
  const C=Array.from({length:deg[a]},(_,j)=>mult(T0[a],f[a],j));
  for(let n=deg[a];n<max;n++){
    const x=mult(S[a],C,n), k=info[n].active.length, M=prod(info[n].Vlocal,info[n].V.map(r=>r[a]));
    for(let b=0;b<k;b++)z[b][n]=gadd(z[b][n],gmul(M[b],x));
  }
 }
 return z;
 }
 let out=[];
 for(const [d,i] of entries){
  let f=deg.map(m=>Array.from({length:m},()=>T()));
  const iz=info[d].active.indexOf(i);
  for(let a=0;a<info[d].active.length;a++)f[a][d]=info[d].Vlocal[a][iz];
  let ans=f;
  for(let j=1;j<new Set(deg).size;j++){
   f=E(f).map(z=>z.map(gneg));
   ans=ans.map((row,a)=>row.map((v,n)=>gadd(v,f[a][n])));
  }
  f=E(f);if(f.some(r=>r.some(z=>gval(z)<Infinity)))throw Error("not nilpotent");
  const G=ans.map((row,a)=>row.map((_,n)=>mult(T0[a],row,n)));
  out.push(entries.map(([n,i])=>G[info[n].active.indexOf(i)][n]));
 }
 return entries.map((_,i)=>out.map(r=>r[i]));
}
const assert=require('node:assert/strict');
const R4=[...roots,T(0,-1)],a=[[5,5,2],[5,3,2],[7,2,1],[5,4,3,2],[6,4,4,1],[2,1,4],[6,3,4],[6,4,3]];
const result=a.map(len=>{
 const R=R4.slice(0,len.length),G=mat(R,len),U=invG(G),V=tier(R,len,12);
 if(U.some((r,i)=>r.some((v,j)=>gval(gadd(v,gneg(V[i][j])))<Infinity)))throw Error(len);
 return price(U);
});
assert.deepEqual(result,[5,4,8,5,6,4,6,6]);
```

This is local marked transport in the model motivated by [Project 03's original offset identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130), not a new reading of the Lean statement or a cross-prime gluing construction.
