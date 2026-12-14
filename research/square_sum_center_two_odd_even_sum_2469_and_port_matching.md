# Center-two square-sum stars: an odd/even join below 2.469 and an exact port bound

Let H(r) be the least label height of an induced subdivided r-star with center 2. Then
```
(16/9 + o(1)) r² ≤ H(r) ≤ (2.469 + o(1)) r².
```
The lower constant is exact for the relaxation in which the leaves are not yet labeled. The upper bound joins a parity-transferred copy of the [5.554 gap-menu construction](https://github.com/eliottcassidy2000/math/blob/6ab14e6140201b051f74cdaa4e6e24a273e2d4e7/research/square_sum_subdivided_star_third_band_6072_20261214.md) to the original bank; they coexist without stray contacts. This does not assert the full-star optimum.

## The two independent residue blocks

The archived normalized chart chooses indices t in a single parity class and odd passing gaps q. Its rectangular contact test is
```
v² + q(2t+q) is a square  iff  v=t.
```
The proof in the archived note uses the lower bound on v, the two targets 3v+4 and 5v+12, and the odd-prime guards on q(2t+q). These target maps preserve either parity. In the factor comparison q(2t+q)=g(2v+g), the product remains odd, so g is odd regardless of the parity of v,t. The guard, no-stray-contact proof and leaf distinctness therefore apply also to the even indices. The density transfers unchanged because all guard moduli are odd and there are equally many indices in either parity class within each odd congruence class, up to a bounded error. Denote the resulting arm density per unit cutoff by D, with 1/D²≈5.5536781434.

Use the original odd chart through M. Those ports are t²−2≡7 mod 8, and leaves q(2t+q)+2≡1 mod 4. Independently run the chart on **even** indices through floor(M/2), but assign
```
even-chart port = 4t²−2 ,   even-chart leaf = 4q(2t+q)+2 .
```
Their sum is four times the normalized contact expression, so the port-leaf incidence is still exact. Since t is even and q is odd, the new ports and leaves are respectively 14 and 6 mod 16. Both stay distinct within their types, and every new port meets center 2 by square (2t)². Center plus even leaf is 8 mod 16; all even port-port and leaf-leaf sums are 12 mod 16. In the mixed chart, odd port plus either even label is 5 mod 8, and odd leaf plus either even label is 3 mod 4. None is square. The odd and even labels cannot coincide. This proves the induced join.

All ports are below M² and all leaves are O(M) since the menus are finite. The arm count is (3D/2)M+O(1); discarding entire arms preserves the induced condition. Thus the squared reciprocal density is four ninths of 5.5536781434, approximately **2.468301397**.

## Exact port-only obstruction

Any root t of a port satisfies t≥3 (t=2 would reproduce the center) and the port label is t²−2. For M≥7 the greatest size of a pairwise nonadjacent port set among t=3,…,M is
```
M−1−floor((M+2)/4).
```
To attain it, discard roots congruent to 2 mod 4. When both remaining roots are odd, their square-sum minus four is 6 mod 8; with one odd and one divisible by four it is 5 mod 8; with both divisible by four it is 12 mod 16. All three residues are nonsquares.

For the upper bound, match every root b=4k−2 (k≥2) to an odd root a. Take a=3k+1 if k is even, and a=3k−4 if k is odd. These are distinct partners: they occupy different classes modulo 3 and each formula is injective. All lie between 3 and M when b≤M and M≥7; the only case with a>b is b=6,a=7. The port pairs are incompatible by the identities
```
(3k+1)² + (4k−2)² − 4 = (5k−1)²,
(3k−4)² + (4k−2)² − 4 = (5k−6)² .
```
This is a matching from the discarded roots into the retained ones. Every independent set must exclude at least its size, which proves equality and the lower bound on H(r).

**Dictionary.** The [quadratic named subdivision](https://github.com/eliottcassidy2000/math/blob/433b31df322f540ea8b49a8eb3090c53eb6dd120/research/ramanujan_square_sum_parallel_ports_quadratic_hub_scale_20261214.md) also guards incidence by separating modular root lifts. The [Petersen switch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/92f193a9ad46a9131b888dec931c6b2e8a02f802/abstract-concepts/erased-strongly-regular-neighborhoods-petersen-switch.md) keeps named ports and warns that a projection does not preserve incidence; here the modular table verifies the projection before gluing. The [tournament flip tally](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) distinguishes literal edges from quotient counts, the same reason the matching counts real port conflicts rather than merely forbidden residues. None of this changes the parallel-multiplicity exponent in the general hub problem.

## Exact replay

```js
const Q=[3,9,11,17,23,27,29,41,81];
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2};
const P=[];for(let p=5;p<7*Math.max(...Q);p+=2)if(prime(p))P.push(p);
const G=(q,t)=>P.every(p=>p>=7*q||p===q||(2*t+q)%p!==0);
function chart(M,parity){
 const T=new Map(),low=[],start=parity?3:4;
 const QA=[3,9,11,17,23,27],QB=[[11,17,23,29],[3,9,27,81],[3,9,11,17,23,27]];
 for(let v=start;3*v+4<=M;v+=2)if(5*v>=M){
  const t=3*v+4,q=Q.find(q=>G(q,t));if(q){low.push(v);T.set(t,q);}
 }
 for(let v=start;5*v<M;v+=2)if(7*v>=M&&5*v+12<=M){
  const a=3*v+4,b=5*v+12,x=QA.find(q=>G(q,a)),y=QB[v%3].find(q=>G(q,b));
  if(x&&y){low.push(v);T.set(a,x);T.set(b,y);}
 }
 for(let t=start;t<=M;t+=2)if(3*t+4>M)low.push(t);
 return low.map(t=>[t,T.get(t)??1]);
}
function join(M){
 const A=[[2,-1]];
 for(const [max,parity,h] of [[M,1,1],[Math.floor(M/2),0,2]]){
  for(const [t,q] of chart(max,parity)){
   const i=A.length;A.push([h*h*t*t-2,0],[h*h*q*(2*t+q)+2,i]);
  }
 }
 return A;
}
let checked=0;
for(const M of [...Array.from({length:180},(_,i)=>i+1),257,501,1001,2001]){
 const A=join(M);
 if(new Set(A.map(a=>a[0])).size!==A.length)throw Error("distinct");
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const x=A[i][0]+A[j][0];
  if(Number.isInteger(Math.sqrt(x))!==(A[i][1]===j))throw Error([M,i,j,A[i],A[j]]);
  checked++;
 }
}
for(let M=7;M<=256;M++){
 const C=new Set(),No=new Set();
 for(let k=2;4*k-2<=M;k++){
  const b=4*k-2,a=k%2?3*k-4:3*k+1;
  if(a<3||a>M||No.has(a)||C.has(b)||!Number.isInteger(Math.sqrt(a*a+b*b-4)))throw Error("matching");
  C.add(b);No.add(a);
 }
 const R=Array.from({length:M-2},(_,i)=>i+3).filter(t=>!C.has(t));
 if(R.length!==M-1-Math.floor((M+2)/4))throw Error("count");
 for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
   if(Number.isInteger(Math.sqrt(R[i]**2+R[j]**2-4)))throw Error("port independence");
 }
}
const fixtures=[257,501,1001,2001].map(M=>(join(M).length-1)/2);
if(checked!==5910678||fixtures.join()!=="164,321,639,1279")throw Error("exact replay");

```
