# Weighted individual-hole Hall duals remove two tight smooth periods

22 December 2026. Extends [Shannon's two-suffix Hall/density bound](https://github.com/eliottcassidy2000/math/blob/bd02443f0f28c91b3991cf7bc2b47ee7408a8824/research/shannon-two-hit-pentagon-smooth-hall-pair-capacity-pruning.md) and the [original marked C5 all-period exclusion](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/research/erdos-sierpinski-fixed-pentagon-all-period-new-axis-exclusion.md).

**Result.** For the first marked pentagon orbit, period 960 and period 1620 cannot support an irredundant distinct-prime two-hit completion with at most 18 guards. This removes two of the previously surviving 43 orbit/period pairs, independently of factor size; the other pairs are not claimed realizable. The obstruction prices each of the 22 base holes separately rather than their total. We deliberately allow 13 hypothetical unused primes at every order above 120, so the certificates need no large cyclotomic factorization.

## Integer dual

Take original prime/order/phase triples (5,4,0),(151,15,10),(13,12,1),(41,20,1),(7,3,0). The holes modulo 60 in order are

2,5,7,11,14,17,19,22,23,26,29,31,34,35,38,43,46,47,50,53,58,59.

Give each hole h a nonnegative integer weight w_h, repeated on each of its L/60 lifts. For an additional guard of order d|L, g=gcd(d,60), its maximum contribution, in units of 60 times weighted site-count, is

C_d = (Lg/d) max_r sum_{h congruent r mod g} w_h.

Disallow r if its class contains a seed double: actual intersection with the double would follow by CRT. If d|60, also disallow a class containing *every* private base residue of any seed guard. This is necessary for irredundance. For d not dividing 60 we do not apply that latter veto. Demand is L times the sum of the weights. Any actual cover must supply at least that demand, since every lifted hole has at least one added hit. Counting repeated hits as fresh only overgrants.

Use the Hall suffix theorem: if U is a nonempty subset of relevant mixed-radix digits, the number of guards fixing some digit in U is at least 1+sum(p-1) over its digits. This follows from a matching autarky: replace each digit by p−1 copies, match to clauses, and use the alternating-reachable deficient set to satisfy all its incident clauses without affecting the remaining ones, contradicting minimal unsatisfiability. A congruence fixes a prefix on each axis. Consequently lowest digit levels (l2,l3,l5) describe the union of suffixes, and a guard touches U iff its order contains at least one corresponding prime power. A level beyond the period exponent describes the empty suffix on that axis.

For a lower quota r on a particular suffix union, partition labels into touching and not touching. Select the r highest C_d in the touching stock, then the 13−r highest remaining scores anywhere. This gives the exact maximum of the relaxed one-quota problem by an exchange argument. Each label is used at most once. If any real solution exists its weighted coverage is bounded by this maximum.

Two short integral certificates (weights in the above hole order):

| L | suffix minima (l2,l3,l5) | quota | weighted maximum | weighted demand |
|---:|---|---:|---:|---:|
|960|(6,2,2)|2|54720|55680|
|1620|(3,4,2)|3|53820|55080|

For 960 the weight vector is (2,3,3,3,2,3,3,3,2,2,3,3,3,2,2,3,3,2,3,3,3,2); the maximizing relaxed orders are 64,64,8,10,24,16,30,40,48,48,60,60,32. For 1620 it is (1,1,1,2,2,1,2,2,1,2,1,3,1,1,2,2,2,1,2,1,2,1); the maximizing orders are 81,81,81,9,10,18,36,36,60,60,27,30,45. The selected orders are an upper-bound stock, not actual simultaneous phases. All arithmetic is integral. The weights were found by increasing prices on undercovered base residues and then rounding; the proof does not rely on convergence of that heuristic.

## Exact replay (JavaScript)

```js
const N=2000000,K=120,S=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!S[p]){P.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=p)S[k]=1}
const known=Array.from({length:K+1},()=>[]);
for(let p of P)if(p>2){let v=1;for(let d=1;d<=K;d++){v=v*2%p;if(v===1){known[d].push(p);break}}}
let phi=[0n],caps=[];
for(let d=1;d<=K;d++){
 let x=(1n<<BigInt(d))-1n;for(let e=1;e<d;e++)if(d%e===0)x/=phi[e];phi[d]=x;
 for(let e=1;e<=d;e++)for(let p of known[e])while(x%BigInt(p)===0n)x/=BigInt(p);
 let ub=0;for(let z=BigInt(N+1);z<=x;z*=BigInt(N+1))ub++;
 caps[d]=known[d].filter(p=>![5,151,13,41,7].includes(p)).length+ub;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const seed=[[4,0],[15,10],[12,1],[20,1],[3,0]],hit=Array.from({length:60},(_,i)=>seed.filter(([d,a])=>i%d===a).length),H=hit.map((h,i)=>h?null:i).filter(x=>x!==null);
function cert(L,W,mins){
 let e=[2,3,5].map(p=>{let n=L,k=0;while(n%p===0){n/=p;k++}return k}),P=[2,3,5];
 let touch=d=>mins.some((t,z)=>t<=e[z]&&d%P[z]**t===0);
 let req=1+mins.reduce((s,t,z)=>s+(e[z]-t+1)*(P[z]-1),0)-seed.filter(([d])=>touch(d)).length,items=[];
 for(let d=1;d<=L;d++)if(L%d===0){
  let n=d<=120?caps[d]:13;if(!n)continue;let g=gcd(d,60),v=0;
  for(let r=0;r<g;r++){
   let xs=Array.from({length:60},(_,i)=>i).filter(i=>i%g===r);
   if(xs.some(i=>hit[i]===2))continue;
   if(d===g&&seed.some(([t,u])=>hit.every((h,i)=>!(h===1&&i%t===u)||i%d===r)))continue;
   let w=H.reduce((s,h,i)=>s+(h%g===r?W[i]:0),0);v=Math.max(v,w*g*(L/d));
  }
  if(v)for(let k=0;k<Math.min(n,13);k++)items.push({d,v});
 }
 // Zero-scoring labels could help a quota, so include them as fictitious
 // touching zero labels, and pad total size with zero labels. In these
 // certificates the touching stock already has at least req positive labels.
 items.sort((a,b)=>b.v-a.v);let A=items.filter(x=>touch(x.d)),B=items.filter(x=>!touch(x.d));
 if(A.length<req)throw Error("need a different bound");
 let C=[...A.slice(0,req),...[...A.slice(req),...B].sort((x,y)=>y.v-x.v).slice(0,13-req)];
 let bound=C.reduce((s,x)=>s+x.v,0),demand=W.reduce((s,x)=>s+x,0)*L;
 if(bound>=demand)throw Error("no exclusion");return [L,req,bound,demand,C.map(x=>x.d)];
}
console.log(cert(960,[2,3,3,3,2,3,3,3,2,2,3,3,3,2,2,3,3,2,3,3,3,2],[6,2,2]));
console.log(cert(1620,[1,1,1,2,2,1,2,2,1,2,1,3,1,1,2,2,2,1,2,1,2,1],[3,4,2]));
```

## Three distinct archive connections

* [Weighted tournament module exterior invariants](https://github.com/eliottcassidy2000/math/commit/192fb8603bdc5568a4b368ca8b36598df80c8ddf): one scalar Hamilton-path count loses the positive weighted path-cover profile. Here one aggregate fresh-hole count similarly misses the individual demand profile; the weight vector is a real separating test, not a relation between tournaments and prime covers.
* [Finite anisotropic dual for marked shell counts](https://github.com/eliottcassidy2000/math/commit/d25e9725a523fdea7462652e5bcad2d8f1f97839): different horizontal reaches are permitted in a shortest-vector certificate. Our anisotropy is discrete hole weighting, rather than a lattice norm; the transferable operation is tailoring the dual test to the marked coordinate.
* [Mixed Kummer minimum sensor bank](https://github.com/eliottcassidy2000/math/commit/f97ad5adc01c656267625307bb65e1a3c95cec81): the order menu's least common multiple is insufficient without a marked covering constraint. Here the digit suffix is a compulsory stock before weighing holes. This is a precise combinatorial analogue, not a transfer of the Chebotarev realization.

The next step is to combine two suffix quotas with nonuniform hole weights, or enumerate the genuinely low-order phases before computing the weighted dual on their residual holes. Neither this nor any finite-period cover theorem proves that there are exactly five Fermat primes.
