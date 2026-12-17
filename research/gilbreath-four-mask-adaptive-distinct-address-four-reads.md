# Four adaptive palette reads without repeating an address

We combine the [distinct-address fixed banks](https://github.com/eliottcassidy2000/math/blob/90b1fb6c75f0385636d3644b53a3afcadefccec1/research/gilbreath-four-mask-distinct-address-and-pair-bank-limits.md), [adaptive mixed moduli](https://github.com/eliottcassidy2000/math/blob/7cb2dbe17b379f215d522377be7069e755d6dc43/research/ramanujan-gilbreath-four-mask-mixed-modulus-adaptive-seven.md), and [three adaptive reads at distinct addresses](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md). The unknown x is a four-bit mask. A query chooses s∈{0,…,15}, a guard S, and modulus z; it returns the product of max(1,s+1−4j) over j∈S∩x, reduced mod z. One symbol can be wrong. No branch can reuse s, even with a different modulus or guard.

* Four adaptive reads with a common modulus first work at **11**. This improves the fixed distinct-address threshold 13.
* Four adaptive reads with freely chosen, reply-dependent moduli first work with **maximum modulus 8**. With address reuse the maximum could be 7; the extra modulus is the exact cost of forbidding reuse.

## Finite certificate and two-input obstruction

For each transcript store masks a whose error is unspent, masks b whose error is spent, and the used address set U. A fiber W gives the successor (a∩W, (b∩W)∪(a∖W), U∪{s}). Search for a legal row all of whose successors succeed. Rows at the same address with identical unordered fiber partitions, including any empty fibers, are equivalent; rows at different addresses cannot be identified. With d reads left and cap q there are at most q^d continuations after padding; an unspent mask needs 1+d(q−1) such continuations in the constant q game. In the mixed game the same inequality is **not** used: branches may have smaller alphabets. The pair obstruction instead works in both games: if two masks can be separated at no more unused addresses than their total remaining lies, an adversary chooses one of their truthful replies at each differing read and spends the two budgets in turn. With single uses, at most that many separating reads can occur along the common transcript. The same argument applies when the number of remaining queries is at most the total remaining lies.

In particular, two errors remain impossible **even with feedback and modulus changes**, since the fourth bit is only visible at addresses 13,14,15. A single erasure and a single error are also impossible: erase the first separating read and spend the two one-error budgets on the remaining two. This is a protocol obstruction, not merely a Hamming argument for prewritten rows.

The replay tests every smaller cap including composites, constructs winning trees at the two listed caps, and runs each winning strategy for all masks, fault locations, and admissible substitutions. All results concern the abstract mask code, not the occurrence of prime gaps.

```js
function solve(q,D,mixed=false){
const F=65535, R=[], sy=Array.from({length:16},()=>Array(16).fill(0));
for(let s=0;s<16;s++){
 const M=new Map();
 for(let S=0;S<16;S++)for(let z=mixed?2:q;z<=q;z++){
  const P=Array(z).fill(0), V=[];
  for(let x=0;x<16;x++){let v=1;for(let j=0;j<4;j++)if((x&S)>>j&1)v=v*Math.max(1,s+1-4*j)%z;P[v]|=1<<x;V.push(v);}
  const k=P.slice().sort((a,b)=>a-b).join();
  if(!M.has(k))M.set(k,{P,s,S,z,V});
  for(let x=0;x<16;x++)for(let y=0;y<x;y++)if(V[x]!==V[y])sy[x][y]|=1<<s;
 }
 R.push(...M.values());
}
const pc=n=>{let s=0;for(;n;n&=n-1)s++;return s}, memo=new Map(),moves=new Map();
function go(a,b,d,U){
 const T=a|b;if(!(T&(T-1)))return true;
 if(!d||(!mixed&&pc(a)*(1+d*(q-1))+pc(b)>q**d))return false;
 if(d<=2&&pc(a)>1||d===1&&a)return false;
 for(let A=T;A;A&=A-1)for(let B=A&(A-1);B;B&=B-1){
  const u=A&-A,v=B&-B,y=31-Math.clz32(u),x=31-Math.clz32(v);
  if(pc(sy[x][y]&~U)<=+(!!(u&a))+(!!(v&a)))return false;
 }
 const k=[a,b,d,U].join();if(memo.has(k))return memo.get(k);
 for(let i=0;i<R.length;i++){
  const {P,s}=R[i];
  if(U>>s&1)continue;
  if(P.every(W=>go(a&W,(b&W)|(a&~W),d-1,U|(1<<s)))){
   memo.set(k,true);moves.set(k,i);return true;
  }
 }
 memo.set(k,false);return false;
}
const yes=go(F,0,D,0);
if(yes)for(let x=0;x<16;x++)for(let j=-1;j<D;j++)for(let w=0;w<q;w++){
 let a=F,b=0,U=0;
 for(let d=D;d>0&&pc(a|b)>1;d--){
  const {P,s,z,V}=R[moves.get([a,b,d,U].join())];
  if(U>>s&1)throw Error('Repeated address');
  U|=1<<s;
  const W=P[D-d===j?w%z:V[x]];
  [a,b]=[a&W,(b&W)|(a&~W)];
 }
 if((a|b)!==(1<<x))throw Error('Bad recovery');
}
return yes;
}
for(let q=2;q<=11;q++)if(solve(q,4,false)!==(q===11))throw Error('fixed '+q);
for(let q=2;q<=8;q++)if(solve(q,4,true)!==(q===8))throw Error('mixed '+q);
```
