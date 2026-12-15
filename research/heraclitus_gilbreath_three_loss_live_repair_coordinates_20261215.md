# Minimum-run coordinates in the odd three-loss wheel

**Scope.** In the only hypothetical odd three-loss route covered by the earlier plateau lemmas, its physical span is at least **155,216,000,000,000,000,000,000**. This is a span bound, not an absolute location cutoff or a proof of Gilbreath.

Use the [actual-prime ordered-run lemma](https://github.com/eliottcassidy2000/math/blob/86a9f430b82000dcc5b75a7c8ef642abdfed5f0c/research/gilbreath-three-loss-ordered-prime-pair-synchronization.md): the first L=345744867380 gaps have sizes 2(1+Ht), t≥0, all primes exceed 97, H≥q=345744867421, and every prime factor of H is at least q. Write M=L/2. Each pair has total quotient c≥1, and extra E=Σ(c−1) gives span 2L+2H(M+E). The [15,015-wheel certificate](https://github.com/eliottcassidy2000/math/blob/9eb198f29e12fe1c97a5a00209019d199e4a92eb/research/gilbreath-three-loss-15015-wheel-prime-13-refinement.md) places H≡−2 mod 15015 in the range at issue. [Nemenyi's repair-coordinate bound](https://github.com/eliottcassidy2000/math/blob/989f14196ddac1b40c47c1ce23725a81a3f00817/research/gilbreath-three-loss-repair-coordinate-unit-density-floor.md) counts unit endpoints. The new step is to count a sparser set for *minimum* pairs, which must also pay for their intermediate prime.

## Two counts on one repair coordinate

Let W be an odd squarefree product of synchronized primes, including 3. A pair with cost c moves the prime endpoint by 2(2+Hc)≡−4(c−1) mod W. At cumulative extra s, its endpoint has residue x(s)=x(0)−4s. Between repairs the minimum pairs leave s unchanged. At cost one the intermediate prime is at offset +2 or −2 modulo W. Exactly one sign is possible modulo 3: +2 at x≡2, −2 at x≡1. Thus s can host any minimum pairs only when x(s) and that signed neighbor are both units. Call such coordinates live.

With k=ω(W), there are U=∏(p−1) unit classes and V=2∏_{p>3}(p−2) live classes. In an interval of E+1 consecutive s, the upper bounds are respectively (E+1)U/W+2^k and (E+1)V/W+2·3^(k−1). For the first bound expand the k one-residue exclusions. For the second split the two mod-3 signs and expand at each other prime the indicator 1−1_{r1}−1_{r2}. The two excluded residues are distinct, and each CRT progression has counting error at most one. This avoids a full-wheel endpoint correction even for billion-sized W.

Every repair departs a distinct unit coordinate. At each live coordinate its consecutive minimum pairs form one run. If the least cap from any unsynchronized prime is j, there are at most j such pairs at each coordinate. Adding the two counts yields
```
M ≤ (E+1)(U+jV)/W + 2^k + 2j·3^(k−1).
```
No periodicity or independent use of the two counts is assumed. One constraint may be stronger than the other in different run regimes.

## Exact finite certificate

Partition by the first unsynchronized prime p after 13. The ordered-run cap is at most p−2; further primes improve it for a known height. The 17 and 19 strata are above target without a census. For 23, 29, 31 there are 596, 71, 3 odd heights after the basic span screen and exclusion of the synchronized class at that p. Better caps and exact trial division leave 4, 0, 0. From 37 onwards the least eligible height on the already synchronized progression alone makes the span too large. In the census every eligible H is below q², so it must be prime by the inherited large-factor condition.

The four survivors have direct one-gap certificates on mod 69, rather than a pair graph. For t<12 every unit-to-unit edge has certified potential difference ≤10^6t−k0; larger t satisfy this automatically by the checked oscillation. Telescoping over L gaps and evaluating the integer ceiling gives the stated result. The source of the one-gap potential device is the [joint wheel thread of results](https://github.com/eliottcassidy2000/math/blob/b5ee7b97e3993a7584b8e7bda408b6ef367012b0/research/gilbreath-three-loss-1155-wheel-sharp-refinement.md). The sieve's inspection of a named intermediate is parallel to the archive's [compressed phase multiplicity obstruction](https://github.com/eliottcassidy2000/each-problem/blob/1e0a4aebd2d1361ffaffbcf8d6221134ea69d64c/gilbreath/terminal-wheel-phase-multiplicity-deletion-bound.md), but here the sequence is nonperiodic and the monotone coordinate is repair cost, not prime index.

```js

const L=345744867380n,M=L/2n,q=345744867421n;
const Ps=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const cd=(a,b)=>(a+b-1n)/b;
const span=(h,c)=>2n*L+2n*h*(M+c);
function isPrime(h){const n=Number(h);if(n%2===0)return false;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true;}
function scan(T){
 let W=15015n,U=5760n,V=2970n,k=5n;
 const out=[];
 for(const p of Ps) {
  const E=j=>cd((M-2n**k-BigInt(j)*2n*3n**(k-1n))*W,U+BigInt(j)*V)-1n;
  let start=cd(q+2n,W)*W-2n; if(start%2n===0n)start+=W;
  if(span(start,0n)>=T){out.push({stop:p});break;}
  const base=span(start,E(p-2));if(base>=T){out.push({p,base:String(base)});}
  else {
   let checked=0,prime=0,keep=[],best=null;
   for(let h=start;span(h,E(p-2))<T;h+=2n*W){if((h+2n)%BigInt(p)===0n)continue;checked++;
    let j=p-2,wit=p;
    for(const ell of Ps){if(ell<p)continue;const x=Number((h+2n)%BigInt(ell));if(!x)continue;let r=1;while(r*x%ell!==1)r++;const J=Math.max(r-2,ell-1-r);if(J<j){j=J;wit=ell;}}
    const B=span(h,E(j));if(B>=T)continue;if(!isPrime(h))continue;
    prime++;keep.push([String(h),j,wit,String(B)]);
   }
   out.push({p,base:String(base),checked,prime,keep});
  }
  W*=BigInt(p);U*=BigInt(p-1);V*=BigInt(p-2);k++;
 }
 return out;
}

const T=155216000000000000000000n,checks=scan(T);
if(checks.map(x=>x.checked??0).join()!= "0,0,596,71,3,0" ||
   checks.map(x=>x.prime??0).join()!= "0,0,4,0,0,0" || checks.at(-1).stop!==37)throw Error("census");
let recovered=[];
for(const row of checks.flatMap(x=>x.keep??[])){
 const h=Number(row[0]),H=BigInt(h),W=69,A=1000000;
 const den=2n*H*L,k=Number(cd((T-2n*L)*BigInt(A),den)+1n);
 const unit=x=>x%3!==0&&x%23!==0,d=Array(W).fill(0),edges=[];
 for(let x=0;x<W;x++)if(unit(x))for(let t=0;t<12;t++){
  const y=(x+2*(1+(h%W)*t))%W;
  if(unit(y))edges.push([x,y,A*t-k]);
 }
 for(let i=0;i<W;i++)for(const [x,y,w] of edges)if(d[y]>d[x]+w)d[y]=d[x]+w;
 const osc=Math.max(...d)-Math.min(...d);
 if(edges.some(([x,y,w])=>d[y]-d[x]>w)||12*A-k<osc)throw Error("potential");
 const Q=cd(BigInt(k)*L-BigInt(osc),BigInt(A));
 if(2n*L+2n*H*Q<T)throw Error("span");
 recovered.push([h,osc]);
}
if(JSON.stringify(recovered)!==JSON.stringify([[347117956183,6219662],[347787234793,6171146],[348233420533,6138893],[348553510303,6403795]]))throw Error("fixtures");

```
