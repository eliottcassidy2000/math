# The 25-site cap-83 projection has a joint Poisson–binomial count

[The permanent pair graph](https://github.com/eliottcassidy2000/math/blob/160f183cd2b98c9d4e12419e9fa8d4bd52055591/research/gilbreath-cap83-permanent-pair-collision-graph.md) gives a 25-site projection with no pair obstruction. This does not automatically factor the joint count, because earlier primes can forbid different sites even when they never collide on the projection. For the *specific complement* of the 14-site cover in that note, the entire degree-25 generating polynomial has 25 distinct real roots at cap 293. The joint count is then Poisson–binomial at every later full cutoff, and under any finite subset of later primes. In particular the pairwise maximum 25 can also be achieved with joint factorization. This does not bound the joint-only maximum if pair factorization is not required.

## Certificate

At a prime with a endpoint-compatible phases, a set T of projected sites survives together with probability (a−k)/a, where k counts eligible sites in T. This is because the legal residue classes on the projection are distinct. Let D be the product of the a's through cap 293, and J_j be D times the sum of joint survivals over j-subsets. The survivor PGF F satisfies D F(1−u)=Σ_j J_j(−u)^j by expanding the product over surviving indicators. Sites with identical eligibility signatures can be grouped for this sum, since each j-subset contributes the same product whenever it picks the same number from each group. This reduces 2^25 subsets to 360,448 group-count choices.

The replay below evaluates D F(1−u) at 26 ordered rationals and checks alternating strict signs. There are 25 disjoint root intervals, certifying the full degree without floating-point roots. Since F is a probability generating polynomial, it has no positive roots, and its normalized real linear factors give the Bernoulli convolution. All primes after 293 are clean on the projection: check to 335, after which offsets are too short for further collisions. [The clean-prime operator](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) preserves real-rootedness. This is a conditional CRT count, not endpoint primality.

## Exact replay (Node.js)

```js
const E=[0,30,62,99,137,167,215,245,275,305,335], n=69797929287393764063439298823113n;
const C=[20,308,2,50,194,119,104,209,218,170,257,68,224,140];
function ck(b){if(!b)throw Error("certificate mismatch")}
const P=Array.from({length:335},(_,i)=>i+1).filter(p=>{
 if(p<2)return false;
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
});
const S=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&!C.includes(x)&&
 P.filter(p=>p<=83).every(p=>(n+2n*BigInt(x))%BigInt(p)!==0n));
ck(S.length===25);
const Q=P.filter(p=>p>83).map(p=>{
 const H=new Set(E.map(x=>x%p));const c=S.map(x=>H.has(x%p)?-1:x%p);
 const V=c.filter(x=>x>=0);ck(V.length===new Set(V).size);
 if(p>293)ck(V.length===25);
 return [p,p-H.size,c];
}).filter(([p])=>p<=293);
const groups=new Map;
for(let j=0;j<S.length;j++){
 const key=Q.map(([p,a,c])=>+(c[j]>=0)).join("");
 groups.set(key,(groups.get(key)??0)+1);
}
const G=Array.from(groups,([k,m])=>[Array.from(k,Number),m]);
const J=Array(26).fill(0n), used=Array(Q.length).fill(0);
let calls=0;
function dfs(i,n,w){
 if(i===G.length){
  let v=w;
  for(let j=0;j<Q.length;j++)v*=BigInt(Q[j][1]-used[j]);
  J[n]+=v;calls++;return;
 }
 const [xs,m]=G[i];let t=1n;
 for(let k=0;k<=m;k++){
  dfs(i+1,n+k,w*t);
  if(k<m){
   t=t*BigInt(m-k)/BigInt(k+1);
   for(let j=0;j<Q.length;j++)used[j]+=xs[j];
  }
 }
 for(let j=0;j<Q.length;j++)used[j]-=m*xs[j];
}
dfs(0,0,1n);
ck(calls===360448&&G.length===16&&J[25]>0n);
function sign(num){
 const x=BigInt(num),d=10000n;let y=J[25],pw=d;
 for(let k=24;k>=0;k--){y=-y*x+J[k]*pw;pw*=d}
 return y>0n?1:y<0n?-1:0;
}
const B=[0,10170,10256,10351,10457,10575,10707,10854,11017,11199,11400,11625,11875,12154,12467,12819,13216,13668,14187,14787,15493,16335,17366,18672,20424,23068];
ck(B.length===26&&B.every((b,i)=>(i===0||B[i-1]<b)&&sign(b)===(i%2?-1:1)));
console.log("verified");
```
