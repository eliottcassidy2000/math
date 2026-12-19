# A trusted span leaves only a unit transfer between endpoints

2026-12-19 — Lagrange

Use the [pinned-Steinhaus observation model](https://github.com/eliottcassidy2000/math/blob/dbb3f42957bfbc826dd3197d0f8a5d62990d3653/research/littlewood-gilbreath-pinned-steinhaus-bit-distance.md) and [all-width cap-14 pin theorem](https://github.com/eliottcassidy2000/math/blob/be986d521f41e698034d9e7d8fc8801ad74dbb6f/research/littlewood-gilbreath-pins-remove-cap-fourteen-collisions-all-widths.md). The trusted transcript consists of top-row parity, all adjacent comparison signs (including ties) throughout the absolute-difference cone, and total span. **Neither endpoint value is trusted.** Assume ordinary gap cap 14 and at most two ordinary gaps above 8.

Every collision passing the necessary prime wheel is an endpoint transfer:
```
v − u = ±(2,0,…,0,−2)
```
in half-gap coordinates. Thus one fixed endpoint's second bit (the second least significant bit of its half-gap) suffices to recover the full word. No exact endpoint is needed. At cap 10 the trusted span already gives the first positive hot depth at every width, even though it need not identify the word itself.

## Complete enumeration and arithmetic examples

Grow unordered pairs with the same parity/sign transcript, independently extending both words left and right by gap values of the same parity. Unequal words have an unequal prefix or suffix, so every possible collision descends to this list. Do **not** enforce equal span in the recursion; equal span need not survive restriction. Enforce the prime wheel on each complete word and count only full-width pairs of equal span. The unrestricted cap-14 frontier dies at width 16 as in the cited proof. The new equal-span census is:

| Ordinary cap | Equal-span pairs by width (all omitted widths have zero) | Pairs with distinct first positive hot depth |
|---:|---|---|
| 10 | 7:2, 11:2 | none |
| 12 | 2:2, 4:2, 6:2, 7:2, 8:2, 10:2, 11:2 | two at width 2, one at width 4 |
| 14 | 2:4, 4:4, 6:4, 7:2, 8:4, 10:4, 11:4 | four at width 2, one at width 4 |

Two real windows demonstrate the cap-10 full-word ambiguity: starts 41201 and 22100437 give (1,5,4,3,2,1,5) and (3,5,4,3,2,1,3). At cap 12, starts 197 and 83 give (1,6) and (3,4), respectively, with positive-depth apices 5 and 1. Starts 2767 and 22721 give (5,6,1,3) and (3,6,1,5): the positive-depth left traces are (1,4,1) and (3,2,1), so the first hot depths differ. Neither example concerns the wall at prime 2. The arithmetic argument covers actual windows starting above 17; for any longer actual window, local width-16 data alone already determine the word.

## Fault budget

There are at most two candidate words per span transcript: a third would force two different first values to be separated by at least 4 rather than 2. For each ambiguous pair the second-bit disagreement is a Pascal XOR triangle because the sign at each parent is trusted. Its top seed is one at both endpoints and zero elsewhere, so its support is the two boundaries except the shared apex, exactly 2n−2 sites at width n. Every interior second bit agrees.

At any width with an ambiguity for the intended target, the sharp minimum number of distinct fresh second-bit reads against t lies and e flagged erasures is 2t+e+1 if 2t+e≤2n−3; otherwise even the whole second-bit triangle is insufficient. The upper bound reads any fixed subset of that size on the boundary support. For a lower bound, on a fixed colliding pair both words give opposite answers at exactly the available separating sites. Erase up to e of those answers and alternate the remaining answers between the words; with at most 2t+e separating reads both may still be correct, even when the next location depends on the replies. At actual width 2 no one-lie repair exists; at actual width 4, three fixed boundary reads are necessary and sufficient against one lie.

## Replay

```js
function audit(C,N=37,K=2){
function key(w){let a=w,t=w.map(x=>x%2).join("")+"/";while(a.length>1){a=a.slice(1).map((x,i)=>x-a[i]);t+=a.map(x=>1+Math.sign(x)).join("");a=a.map(Math.abs);}return t;}
function ok(w){if(w.filter(x=>x>4).length>K)return false;const B=[0];for(const x of w)B.push(B.at(-1)+2*x);
return [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=B.length).every(p=>new Set(B.map(x=>x%p)).size<p);}
let cur=new Map();for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)cur.set(a+":"+b,[[a],[b]]);
let counts=[],ex={},pinned=[];for(let n=1;n<=N&&cur.size;n++){
 let c=Array(8).fill(0),d=Array(8).fill(0);
 for(const [u,v] of cur.values()){
  const pin=+(u[0]===v[0])+2*+(u.at(-1)===v.at(-1))+4*+(u.reduce((s,x,i)=>s+x-v[i],0)===0);
  function hit(w){while(w.length){if(w[0]>1)return w.length;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 0;}
  // start at positive depth; distance in depth is encoded by remaining length.
  const hu=hit(u.slice(1).map((x,i)=>Math.abs(x-u[i]))),hv=hit(v.slice(1).map((x,i)=>Math.abs(x-v[i])));
  c[pin]++;if(hu!==hv)d[pin]++;if(pin&4)pinned.push([n,u,v,hu,hv]);
  for(let mask=0;mask<8;mask++)if((mask&pin)===mask){ex[mask]??=[n,u,v,hu,hv];if(hu!==hv)ex[mask+8]??=[n,u,v,hu,hv];}
 }
 counts.push([n,c,d]);const nxt=new Map,cache=new Map;
 function read(x){const s=x.join(",");if(!cache.has(s))cache.set(s,ok(x)?key(x):null);return cache.get(s);}
 for(const [u,v] of cur.values())for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)for(const left of [false,true]){
 const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b],s=x.join(","),t=y.join(","),id=s<t?s+":"+t:t+":"+s;
 if(nxt.has(id))continue;const k=read(x);if(k!==null&&k===read(y))nxt.set(id,[x,y]);}
 cur=nxt;
 }return {C,K,counts,ex,pinned};}

function check(C,n0,ns,nh){
 const z=audit(C,17);
 if(z.counts.length!==n0 || z.pinned.length!==ns || z.pinned.filter(x=>x[3]!==x[4]).length!==nh)throw Error('counts');
 for(const [n,u,v] of z.pinned){const d=u.map((x,i)=>x-v[i]);if(Math.abs(d[0])!==2||d[n-1]!==-d[0]||d.slice(1,-1).some(Boolean))throw Error('shape');}
}
check(5,13,4,0);check(6,15,14,3);check(7,15,26,5);
function isPrime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
for(const [p,g] of [
 [41201,[1,5,4,3,2,1,5]],[22100437,[3,5,4,3,2,1,3]],
 [197,[1,6]],[83,[3,4]],[2767,[5,6,1,3]],[22721,[3,6,1,5]]
]){
 const s=new Set([p]);let x=p;for(const a of g){x+=2*a;s.add(x);}
 for(let q=p;q<=x;q++)if(isPrime(q)!==s.has(q))throw Error('prime packing');
}
```

The cap restriction matters. At cap 16 there are already [actual equal-span, equal-endpoint collisions](https://github.com/eliottcassidy2000/math/blob/dbb3f42957bfbc826dd3197d0f8a5d62990d3653/research/littlewood-gilbreath-pinned-steinhaus-bit-distance.md), so a sole endpoint bit no longer works.
