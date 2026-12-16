# The 28-site CRT count factors despite permanent pair obstructions

Start with the [25-site real-root certificate](https://github.com/eliottcassidy2000/math/blob/6766337bbd948e2c72a02de4a54d43416bda0d50/research/gilbreath-cap83-joint-poisson-binomial-on-25-sites.md), and add half-offsets 140, 170, and 224. The count of surviving sites on the enlarged projection is Poisson–binomial already at 293 and after any subset of later primes. Nonetheless the included pair (117,224) has a [permanent nonreal pair-count obstruction](https://github.com/eliottcassidy2000/math/blob/160f183cd2b98c9d4e12419e9fa8d4bd52055591/research/gilbreath-cap83-permanent-pair-collision-graph.md). Joint count factorization therefore does not imply pairwise factorization. The joint-only maximum is at least 28, beyond the pairwise maximum of 25; no upper bound below 39 is claimed.

Fix which added sites are included in a factorial moment. At each prime count their distinct legal buckets; each included core address adds one more bucket unless protected or coincident with an already counted bucket. The original core has distinct legal buckets internally, so identical core eligibility vectors can be grouped with binomial multiplicities conditional on the added addresses. Let J_j be the raw sum of joint survivor counts over j-subsets and D the product of eligible class counts. The polynomial D x^28 F(1-1/x), where F is the count PGF, has coefficients (-1)^j J_j in descending order. Alternating strict signs at 29 ordered rationals certify 28 roots in (0,1), which are the Bernoulli parameters. After 293 the residues are clean: check before 335, and larger primes exceed the span. The [clean transition](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) then preserves the factorization.

## Exact Node.js replay

```js
const E=[0,30,62,99,137,167,215,245,275,305,335], r=69797929287393764063439298823113n;
const C=[20,308,2,50,194,119,104,209,218,170,257,68,224,140], extra=[224,140,170];
function ck(x){if(!x)throw Error("certificate")}
const P=Array.from({length:334},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;
});
const S=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&!C.includes(x)&&
 P.filter(p=>p<=83).every(p=>(r+2n*BigInt(x))%BigInt(p)!==0n));
ck(S.length===25&&S.includes(117));
ck(extra.every(x=>P.filter(p=>p<=83).every(p=>(r+2n*BigInt(x))%BigInt(p)!==0n)));
for(const p of P.filter(p=>p>293))ck(new Set([...E,...S,...extra].map(x=>x%p)).size===39);
const Q=P.filter(p=>p>83&&p<=293).map(p=>[p,new Set(E.map(x=>x%p))]);
for(const [p,H] of Q){const b=S.map(x=>x%p).filter(y=>!H.has(y));ck(new Set(b).size===b.length);}
const J=Array(29).fill(0n);let leaves=0;
for(let mask=0;mask<8;mask++){
 const X=extra.filter((_,i)=>mask>>i&1);
 const U=Q.map(([p,H])=>new Set(X.map(x=>x%p).filter(x=>!H.has(x))));
 const a=Q.map(([p,H],i)=>p-H.size-U[i].size);
 const g=new Map;
 for(const x of S){
  const k=Q.map(([p,H],i)=>+(!H.has(x%p)&&!U[i].has(x%p))).join("");
  g.set(k,(g.get(k)??0)+1);
 }
 const G=[...g].map(([k,m])=>[[...k].flatMap((b,i)=>b==="1"?[i]:[]),m]);
 function dfs(i,n,w){
  if(i===G.length){for(const t of a)w*=BigInt(t);J[n]+=w;leaves++;return;}
  const [q,m]=G[i];let t=1n;
  for(let k=0;k<=m;k++){
   dfs(i+1,n+k,w*t);
   if(k<m){t=t*BigInt(m-k)/BigInt(k+1);for(const j of q)a[j]--;}
  }
  for(const j of q)a[j]+=m;
 }
 dfs(0,X.length,1n);
}
ck(leaves===5611520&&J[28]>0n);
const nums=[0,4210,4776,5220,5605,5949,6263,6552,6819,7068,7303,7525,7736,7936,8127,8307,8478,8640,8793,8936,9071,9198,9316,9425,9526,9620,9705,9783,9855];
const coeff=J.map((v,j)=>(j%2?-v:v)*10000n**BigInt(j));
for(const [i,n] of nums.entries()){
 const value=coeff.reduce((v,c)=>v*BigInt(n)+c,0n);
 ck(i%2 ? value<0n : value>0n);
}
console.log("verified");
```
