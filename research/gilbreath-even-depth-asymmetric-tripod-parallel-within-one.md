# An asymmetric two-fiber theta gives even-depth parallel repair within one cell

The [no-reread two-fiber panel](https://github.com/eliottcassidy2000/math/blob/00b12e3c2ca01bb2b5f0371d4762e725101ce582/research/gilbreath-balanced-literal-tripod-no-rereads.md) hits the unrestricted parallel benchmark at odd binary depth. At even depth N=2^(2m), m≥2, the following explicit asymmetric splice yields a balanced N+1-read panel and a distinct-cell parallel repair within **one** of the unrestricted optimum. It complements the [all-depth 12-position theta](https://github.com/eliottcassidy2000/math/blob/ef1b3f469ccca5c4dcd9f2930cf275c1fe30ff37/research/gilbreath-balanced-theta-nonwrapping-dyadic-first-panel.md), whose physical parallel chords can be sparse.

Write N=4h and h=3j+1. For N≥64 use two fibers of length 2h with the same three ports h+j−1,h−1,2h−1, and connect corresponding ports by stride 2h. The left tripod centered at j is the old one: A descends j,…,0 and jumps to h, finishing in increasing order at h+j−1; B is j,…,h−1; C is j,h+j,…,2h−1. The right tripod (in its own coordinates) is centered **one higher**, at j+1:
```
A': j+1, j−1,...,0, h,...,h+j−2, h+j, h+j−1
B': j+1, j, j+2,...,h−1
C': j+1, h+j+1,...,2h−1.
```
All gaps are powers of two (the changes use strides 1,2,h), the arms cover the fiber, and the ports stayed put. Put a=2j. The left lengths (a,a,a+1) and right lengths (a+1,a,a) make three chains of lengths (2a+2,2a+1,2a+2). This is the unrestricted optimal balance at these N.

## One parallel round after the lie is detected

Read each pair of matching **internal** vertices of the two affected arms, excluding roots and ports. The shared internal coordinates occur in the same order along both arms, so the answers are nested interval tests around the center link. Read two side flags at the ports, each against a vertex of one of the other arms of the *same* fiber: for A use h+j+1, for B use 2h−1, and for C use h−1. Those references are physically accessible by stride 2 or h and unaffected by a lie in this branch. They distinguish left, right, and center.

With common-depth and side answers, the only remaining ambiguity is an interval containing a nonshared internal vertex; adjacent fault positions differ by exactly the sign at that vertex. For A there is one nonshared internal vertex h+j in the right fiber; compare it to j in B' (stride h). For C there is one h+j in the left fiber; compare it to h+j−1 in left A (stride 1). For B there is one nonshared internal site in each fiber, the two first vertices after the roots. Compare each to the **other fiber's root of that same coordinate** by stride 2h. All these extra flags are fixed before the final batch and distinguish the remaining positions without reading an old first-panel edge. A and C use (a−1)+2+1=a+2 cells; B uses (a−2)+2+2=a+2. The unrestricted lower bound is ceil((2a+2)/2)=a+1. Thus the largest branch is decoded with at most that lower bound plus one. This statement does not assert the one-cell surcharge is necessary.

For N=16 use the [12-position balanced theta](https://github.com/eliottcassidy2000/math/blob/ef1b3f469ccca5c4dcd9f2930cf275c1fe30ff37/research/gilbreath-balanced-theta-nonwrapping-dyadic-first-panel.md) and these three four-cell batches, one per respective branch:
```
(0,2),(0,4),(1,3),(2,6)
(1,9),(3,5),(5,13),(7,15)
(0,2),(2,10),(3,11),(8,12)
```
All are fresh dyadic cells; checking interval signatures gives full separation. At N=64 the new even-depth benchmark is 65+12 total; at N=1024 it is 1025+172. This is a parity-repair construction once a first-panel syndrome is given, not a bound for the true integer prime-gap wall.

```js

const seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i);
function design(N){
 const h=N/4,l=2*h,j=(h-1)/3; if(N<64||j%1)throw Error("input");
 const A=[j,...seq(0,j-1).reverse(),...seq(h,h+j-1)];
 const B=seq(j,h-1);
 const C=[j,...seq(h+j,2*h-1)];
 const aa=[j+1,...seq(0,j-1).reverse(),...seq(h,h+j-2),h+j,h+j-1];
 const bb=[j+1,j,...seq(j+2,h-1)];
 const cc=[j+1,...seq(h+j+1,2*h-1)];
 const left=[A,B,C],right=[aa,bb,cc],R=[h+j-1,h-1,2*h-1],outside=[h+j+1,2*h-1,h-1];
 const theta=left.map((p,i)=>[...p,...[...right[i]].reverse().map(v=>l+v)]);
 const banks=left.map((p,i)=>{
  const u=new Set(right[i].slice(1,-1));
  const W=p.slice(1,-1).filter(v=>u.has(v)).map(v=>[v,l+v]);
  W.push([R[i],outside[i]],[l+R[i],l+outside[i]]);
  if(i===0)W.push([l+h+j,l+j]);
  if(i===1)W.push([j,l+j],[j+1,l+j+1]);
  if(i===2)W.push([h+j,h+j-1]);
  return W;
 });
 return {theta,banks};
}
function check(N){const {theta,banks}=design(N);const key=(a,b)=>Math.min(a,b)+":"+Math.max(a,b);let E=new Set,site=new Set;
const ok=(a,b)=>{const q=Math.abs(a-b);return q>0&&!(q&(q-1));};
for(const p of theta){for(const x of p.slice(1,-1)){if(site.has(x))throw Error("overlap");site.add(x);}for(let i=1;i<p.length;i++){if(!ok(p[i-1],p[i]))throw Error("theta");E.add(key(p[i-1],p[i]));}}
if(E.size!==N+1||site.size!==N-2)throw Error("size");
for(let i=0;i<3;i++){const p=theta[i],len=p.length-1,B=banks[i];const pos=new Map(p.slice(1,-1).map((x,j)=>[x,j+1]));const P=x=>pos.get(x)??len+1; if(new Set(B.map(ab=>key(...ab))).size!==B.length||B.some(ab=>!ok(...ab)||E.has(key(...ab))))throw Error("bank");
const S=new Set;for(let t=0;t<len;t++)S.add(B.map(([a,b])=>+( (P(a)<=t) !== (P(b)<=t))).join(""));
if(S.size!==len)throw Error("signature "+[N,i,S.size,len]);}
return [N,theta.map(a=>a.length-1),banks.map(a=>a.length)];
}
console.log([64,256,1024,4096].map(check))
```
