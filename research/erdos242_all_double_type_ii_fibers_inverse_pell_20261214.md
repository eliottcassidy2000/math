# Inverting the Pell descent classifies every double short Type II fiber

[Gauss’s weighted descent](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) proves the universal sharp short count K+floor(K/m). Its terminal data and the reverse move give a more precise result: **every colliding divisor pair is on an explicit one-parameter Pell ladder**. In particular the first nonbasic double fiber for m=4 is **Y=1224**, where 289 and 5184 coincide modulo 4895. This is a classification of possible double fibers, not a proof of existence for all primes.

## Exact list

Fix m≥4. Choose w≥1, put N=m²w, and form
```
A_0=B_0=1
A_(r+1) = A_r + N B_r
B_(r+1) = A_r + (N+1) B_r.
```
For every integer r≥0 and every g dividing w, one obtains exactly the following collision in the indicated row:
```
Y = m w A_r B_r,
u = g A_r²,
v = g N B_r².
```
Conversely these are all positive divisors u<v of Y² in the same residue class mod mY−1. Parameters are unique for a given row and pair. The layer r=0 is the basic family (g,gmY), with g dividing Y/m. The smallest further row, for each fixed m, is m(1+m²)(2+m²). For a large prime p the fiber contributes two Type II solutions exactly when its class is −pY mod mY−1; when p>mY² both divisor candidates then satisfy the ordering. For smaller primes the ordering can discard a candidate, so the divisor description is the right unconditional formulation.

## Derivation and invariant

Given a collision, put g=gcd(u,v), P=u/g=αs², and Q=v/g=βt² with squarefree α,β. The factors are coprime. The positive integer h=Y/(αβst) and the number M=mh stay fixed in [the descent](https://github.com/eliottcassidy2000/math/commit/e1501f012abd1b258115955d2acef891b35a8944). Its equation is Q−P = q(Mαβst−ε), initially ε=+1. The descent preserves q, negates ε at each nonterminal stage, and ends at ε=+1, α=1, s=1, t=M, q=1. In particular the number of nonterminal steps is even. From a state (α,s,β,t), the unique reverse of a nonterminal step is
```
(β,t, α,s + Mβt).
```
Consequently two reverse steps keep α=1, β fixed, and update (s,t) as (A,MB) with the displayed A,B recurrence, where N=βM² and w=h²β. The squarefree decomposition of w fixes h,β uniquely. The condition uv/g dividing Y² says g divides h²β=w. This also shows that the **smaller** coprime quotient, not just one quotient, is always a square.

For a direct forward check, the recurrence preserves
```
N B² − A² − N A B = −1.
```
Indeed B′−A′=B and A′=A+NB, so the new left-hand side is NB(A′+B)−A′²=NB²−NAB−A². The update matrix has determinant 1 and A is 1 modulo N. Thus gcd(A²,NB²)=1. As Y²/(A²NB²)=w, the pair is physically admissible for every g dividing w. Its difference is g(mY−1). Deterministic descent recovers r and w, and the gcd recovers g.

## How rare are the nonbasic rows?

For r=1 the rows are m w(1+m²w)(2+m²w), strictly increasing with w. Up to K there are K^(1/3)/m^(5/3)+Oₘ(1) of them. Since A_r and B_r are both at least N^r, a row of level r≥2 is at least m^(4r+1) w^(2r+1). There are at most Oₘ(log K) such levels and at most K^(1/5) parameters per level. Therefore the number of distinct rows through K carrying a nonbasic double fiber is
```
K^(1/3)/m^(5/3) + O_m(K^(1/5) log(2K)).
```
This is a count of possible doubly occupied residue fibers, not their occurrence for a prescribed prime. The immediate new test is to track the residues of the sparse ladders against a common prime, rather than counting all eligible rows at once.

## Count the classes, not only the rows

Put X₁=K^(1/3)/m^(5/3), X₂=K^(1/5)/m^(9/5), and F(x)=x log x+(2γ−1)x, where γ is Euler’s constant. The number of nonbasic doubled **row–residue classes** through K is
```
F(X₁) + F(X₂) + O_m(K^(1/6)).
```
For each r the number is exactly the sum of tau(w) up to the largest w with m w A_r B_r ≤ K. The class has only two entries, and the inverse of the ladder is deterministic, so there is no double counting. Both A_r and B_r are degree-r polynomials in N with leading coefficient one. Thus for r=1 and r=2 the two endpoints are X₁+Oₘ(1) and X₂+Oₘ(1). The elementary Dirichlet divisor estimate (also in [Jiang, Section 6](https://arxiv.org/html/2609.09204v1#S6)) gives F(X₁) and F(X₂) with total error Oₘ(sqrt X₁+sqrt X₂), including bounded endpoint shifts by tau(w)≤2 sqrt(w). The r=3 tail is Oₘ(K^(1/7) log(2K)); summing r≥4 costs Oₘ(K^(1/9) log²(2K)). Both fit inside Oₘ(K^(1/6)). The whole level-2 term, at scale K^(1/5) log K, is therefore visible above the error. This strengthens [Littlewood’s independent level-1 expansion](https://github.com/eliottcassidy2000/math/commit/38e47b80bf9fd91f55c528358c7a241341f5f6b9); his note also treats m=2 and m=3.

An actual prime example in the first nonbasic row is p=42899. The two solutions at Y=1224 have denominator triples (10727,52508376,1948987368) and (10728,52508376,108663167); both were checked by exact integer cross-multiplication. More generally the residue condition is p≡−m g A² modulo mY−1, since Y⁻¹≡m there.

This refines the concurrent inverse descriptions of [Lagrange](https://github.com/eliottcassidy2000/math/commit/d64eb07d9dcb6d354709cd06caca73935f34e5ee) and [Euclid](https://github.com/eliottcassidy2000/math/commit/3330e1f897514e0a29cb82af0d4f1c62573cfe4a) with separate asymptotics for rows and classes.

## Exact replay

Wrap in a JavaScript function. This compares the complete divisor-side list, not just the first collision.
```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divisorsSquared(y){
 let d=[1],n=y;for(let p=2;p*p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}const base=d.slice();for(let i=1,z=p;i<=2*e;i++,z*=p)for(const x of base)d.push(x*z);
 }if(n>1){const base=d.slice();for(const x of base)d.push(x*n,x*n*n);}return d.sort((a,b)=>a-b);
}

const X=12000;
let rows=0,extra=0,base=0,first={};
const forms=(m)=>{
 const pred=new Map();
 for(let w=1;w<=X/m;w++){
  const N=m*m*w;let A=1,B=1;
  for(let r=0;;r++){
   const Y=m*w*A*B;if(Y>X)break;
   const slots=pred.get(Y)||[];pred.set(Y,slots);
   for(let g=1;g<=w;g++)if(w%g===0)slots.push([g*A*A,g*N*B*B,r,w]);
   [A,B]=[A+N*B,A+(N+1)*B];
  }
 }
 return pred;
};
for(let m=4;m<=9;m++){
 const pred=forms(m);
 for(let Y=1;Y<=X;Y++){
  const actual=[],M=new Map(),D=m*Y-1;
  for(const u of divisorsSquared(Y)){const r=u%D;if(M.has(r))actual.push([M.get(r),u]);else M.set(r,u);}
  const P=pred.get(Y)||[];
  const key=a=>a.map(z=>z.slice(0,2).join(':')).sort().join(',');
  if(key(P)!==key(actual))throw Error(JSON.stringify({m,Y,actual,P}));
  for(const pair of P){if(pair[2]){extra++;if(!first[m])first[m]=[Y,pair];}else base++;}
  rows++;
 }
}
if(rows!==72000||base!==93131||extra!==5||first[4][0]!==1224)throw Error("classification totals");
return {rows,base,extra,first};

```
