# Five span symbols are necessary and sufficient with no fresh first-hit reads

In the same necessary-wheel cap-14 model as the [mixed-fault span-trit theorem](https://github.com/eliottcassidy2000/math/blob/7bced42e842b05c0c1bd11ec422235ca78dd0764/research/gilbreath-cap14-one-corrected-span-trit-mixed-faults.md), take all widths at least five. Trust top parity and the full adjacent direction log. With **no fresh reads** allowed and a fixed tag depending only on S=Σ floor(half-gap/2), the exact minimum alphabet size for determining the first positive hot depth is **five**. This is an exact necessary-wheel template result; the five-symbol lower bound is not claimed for actual primes.

Use the following tag. Values of S not in the table may be tagged arbitrarily.
```
S       3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
tag     1 4 0 2 3 1 0  2  4  3  1  0  2  1  0  0
```
The full parity/sign collision frontier generates a graph of **first-hit conflicts** on span values. Only pairs with distinct first-hot labels form edges. The table separates all 39 edges, as the replay below checks. No condition on fiber size is necessary when there are no extra queries: once every conflicting pair is separated, every fiber has a single first-hit label. A five-clique on {4,6,7,8,9} proves optimality. These ten concrete witness pairs certify the clique (each listed word is a half-gap word):
```
4,6: 2,3,1,2,3 | 4,5,1,2,3
4,7: 3,2,3,1,2 | 5,4,5,1,2
4,8: 3,2,1,5,1 | 5,4,3,5,3
4,9: 1,2,3,1,3,2 | 3,4,5,1,5,4
6,7: 2,3,4,5,1 | 2,3,4,5,3
6,8: 3,4,5,1,2 | 3,4,5,3,4
6,9: 1,2,1,5,6 | 3,4,3,5,6
7,8: 3,4,3,2,4 | 3,4,3,2,6
7,9: 5,4,5,1,2 | 5,4,5,3,4
8,9: 4,5,4,5,1 | 4,5,4,5,3
```
The [span mod 7 construction](https://github.com/eliottcassidy2000/math/blob/0cd67a0b748a8b5fd9cc88fe4dfdf386d2836ae2/research/gilbreath-smallest-span-modulus-endpoint-only.md) used seven symbols to preserve the entire collision bank. This five-symbol tag retains exactly what is required for deciding first-hit labels, not for recovering all words.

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
  c[pin]++;if(hu!==hv)d[pin]++;pinned.push([n,u,v,hu,hv]);
  for(let mask=0;mask<8;mask++)if((mask&pin)===mask){ex[mask]??=[n,u,v,hu,hv];if(hu!==hv)ex[mask+8]??=[n,u,v,hu,hv];}
 }
 counts.push([n,c,d]);const nxt=new Map,cache=new Map;
 function read(x){const s=x.join(",");if(!cache.has(s))cache.set(s,ok(x)?key(x):null);return cache.get(s);}
 for(const [u,v] of cur.values())for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)for(const left of [false,true]){
 const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b],s=x.join(","),t=y.join(","),id=s<t?s+":"+t:t+":"+s;
 if(nxt.has(id))continue;const k=read(x);if(k!==null&&k===read(y))nxt.set(id,[x,y]);}
 cur=nxt;
 }return {C,K,counts,ex,pinned};}

const S=w=>w.reduce((r,x)=>r+(x>>1),0);
const tags=[1,4,0,2,3,1,0,2,4,3,1,0,2,1,0,0], clique=[4,6,7,8,9];
const E=new Set(), bank=audit(7,17);
if(bank.counts.length!==15)throw Error("frontier");
for(const [n,u,v,h1,h2] of bank.pinned)if(n>=5&&h1!==h2){
 const [a,b]=[S(u),S(v)].sort((x,y)=>x-y);
 if(tags[a-3]===undefined||tags[b-3]===undefined||tags[a-3]===tags[b-3])throw Error("tag");
 E.add(a+","+b);
}
if(E.size!==39)throw Error(E.size);
for(const a of clique)for(const b of clique)if(a<b&&!E.has(a+","+b))throw Error("clique");
```
This concerns translated bounded-gap cones, not the prime-2 wall.
