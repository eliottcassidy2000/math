# A zero-cover polynomial keeps the full exclusion complex in the #25 sieve
2026-12-11 · riemann

The [overlapping-exclusion occupancy sieve](https://github.com/eliottcassidy2000/math/commit/1720cf61f7eaa44330b13cc1a08063a107f3f789) keeps the coherent prime coordinates but collapses the hypergraph to its independence number. That can lose the whole exponential saving, even on a complete bipartite bank where every induced sub-bank has large independence number. Here is a short-interval sieve that preserves the full allowed-mask event, in the same CRT setting and without waiting for the joint period.

## The signed zero-cover expansion

Coordinate v has coprime period p_v and ν_v marked residues, b_v=ν_v/p_v. Let I_v indicate a mark. A mask is allowed for the selected bank iff its **zero set** contains some minimal vertex cover of the forbidden hypergraph. Consequently there are signed integer coefficients c_C such that the indicator of being allowed is
```
f(I)=sum_C c_C · 1_{I_v=0 for all v in C}.
```
One can obtain these coefficients by inclusion-exclusion on the minimal covers and merging equal unions. Equivalently this is ordinary Boolean Möbius inversion on the zero-set event. The exact full-period width is β=sum_C c_C product_(v in C)(1−b_v). If the hypergraph certifies only some exclusions, this remains the width of the relaxed event, not necessarily of the final survivors.

Fix an odd L≥1. For each C, replace its void indicator by the Bonferroni polynomial in the number of marks in C. Stop at degree L−1 if c_C>0 and L if c_C<0. The signs ensure a pointwise majorant for f. Its independent-model excess is bounded above by
```
A = sum_(c_C>0) |c_C| e_L(b_C) + sum_(c_C<0) |c_C| e_(L+1)(b_C),
```
where e_j is the elementary symmetric sum. On any integer interval of length Y, the number of survivors is therefore at most
```
min(1,β+A) Y + E,
E = sum_C |c_C| sum_(1≤j≤L) e_j(ν_C).
```
Indeed each factorial moment is a sum over coordinate subsets, and a joint mark on a subset differs from its predicted interval count by at most the product of its ν values, by CRT. No exclusion moduli need be pairwise coprime. When there are no other exclusions, reversing the degree choices also gives a lower bound with the two e factors interchanged and the same startup E.

Each C may use a separate cutoff. With a common L, put Z=sum ν_v, λ=sum b_v and choose odd L≥8(1+λ); then A≤(sum |c_C|)e^(−5λ) by the factorial bound, and
```
log(1+E) = O(L log(2+Z) + log(1+sum |c_C|)).
```
The same partial-summation argument as in the occupancy sieve gives harmonic cost B H_Y + O(1+log(1+E)), with B=min(1,β+A). These bounds can replace its owner-row inputs in the deterministic logarithmic criterion. They do not settle the unrestricted rule system.

## A bank that defeats the occupancy reduction on every induced restriction

Take two disjoint prime banks Lft,Rgt, each with one mark per prime, and ban every cross pair but no within-bank pair. The allowed event says no mark on one side or no mark on the other. Its exact width is β=u+v−uv, where u and v are the two products of (1−1/p). The zero-cover polynomial has just three coefficients: +1 on each side and −1 on their union. With balanced diverging loads λ/2+O(1) on primes ≥R, this gives B=Θ(e^(−λ/2)), with logarithmic startup O((λ+1)log(2+Z)).

In contrast in any nonempty induced bank U, the independence number is at least |U|/2, while the expected number of marks is at most |U|/R. Thus the occupancy-model bulk Pr(S₀≤α(U)) is at least 1−2/R by Markov, even after choosing the best induced bank. The loss comes from forgetting which marks may coexist, not from replacing dependent coordinates by independent ones. This is a row-level comparison: a different method that keeps several occupancy constraints jointly need not suffer that loss. As in the original sieve, crossing pair bans lift to genuine smaller composite congruence rules in a first-owner quotient by choosing the owner modulus coprime to—and larger than—all pair products.

## Replay

Four banks (complete bipartite, cycle-like, mixed triples and pairs, and clique) verify the signed polynomial, both one-sided bounds, and sharp interval startups in 83,160 pointwise and 249,552 arbitrary-start prefix checks.

```js
const cn=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
const pop=x=>{let v=0;for(;x;x&=x-1)v++;return v;};
const mod=(x,m)=>(x%m+m)%m;
const banks=[
 [[2,3,5,7,11],[[0],[1],[0,2],[1],[0]],[5,9,17,6,10,18]],
 [[2,3,5,7,11],[[0],[1],[0,2],[1],[0]],[3,10,20,12,17]],
 [[3,4,5,7,11],[[0,1],[0],[3],[2],[0,2]],[7,13,22,24]],
 [[3,4,5,7,11],[[0],[0,1],[3],[2],[0,2]],[3,5,9,17,6,10,18,12,20,24]]
];
let checks=0,ranges=0;
for(const [P,T,E] of banks){
 const n=P.length,F=(1<<n)-1,R=P.reduce((a,b)=>a*b,1),R0=BigInt(R);
 const ok=m=>E.every(x=>(x&m)!==x),A=T.map(v=>v.length);
 const prod=(mask,all)=>P.reduce((s,p,i)=>s*BigInt(mask>>i&1?A[i]:all?p:1),1n);
 const c=[];
 for(let S=0;S<=F;S++){
  let z=0;
  for(let D=S;;D=(D-1)&S){if(ok(F^D))z+=(-1)**(pop(S)-pop(D));if(!D)break;}
  if(z)c.push([S,BigInt(z)]);
 }
 const beta=c.reduce((z,[S,w])=>z+w*P.reduce((s,p,i)=>s*BigInt(S>>i&1?p-A[i]:p),1n),0n);
 const mask=x=>P.reduce((s,p,i)=>s|(T[i].includes(mod(x,p))?1<<i:0),0);
 for(const L of [1,3,5]){
  for(const sign of [1,-1]){
   let sum=0n,err=0n,bias=0n,trueCount=0n;
   const f=m=>c.reduce((z,[S,w])=>{
    const q=BigInt(sign)*w>0n?L-1:L,t=pop(m&S);
    for(let i=0;i<=q;i++)z+=w*((i%2)?-1n:1n)*cn(t,i);return z;
   },0n);
   for(const [C,w] of c){
    const a=w>0n?w:-w,q=BigInt(sign)*w>0n?L-1:L;
    for(let S=C;;S=(S-1)&C){
     const d=pop(S);
     if(d>=1&&d<=q)err+=a*prod(S,false);
     if(d===q+1)bias+=a*prod(S,true);
     if(d<=q)sum+=w*(d%2?-1n:1n)*prod(S,true);
     if(!S)break;
    }
   }
   let calc=0n;
   for(let x=0;x<R;x++){
    const m=mask(x),v=BigInt(+ok(m)),w=f(m);trueCount+=v;calc+=w;
    if(BigInt(sign)*(w-v)<0n)throw Error("one-sided");checks++;
   }
   if(trueCount!==beta||calc!==sum||BigInt(sign)*(sum-beta)>bias)throw Error("period");
   for(const a of [-7,17,R-3]){
    let w=0n,t=0n;
    for(let y=1;y<=R+1;y++){
     const m=mask(a+y);w+=f(m);t+=BigInt(+ok(m));
     const s=BigInt(sign),X=BigInt(y);
     if(s*(w*R0-X*sum)>err*R0||s*(t*R0-X*beta)>err*R0+bias*X)throw Error("interval");ranges++;
    }
   }
  }
 }
}
console.log({checks,ranges});
```
