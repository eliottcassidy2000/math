# The small-cap four-mark digit cutoff has a four-history local certificate

[Riemann's exact finite observer](https://github.com/eliottcassidy2000/math/blob/acb1c7064a4b77bc59fc067a1e330050cbc019d2/research/riemann-gilbreath-four-marks-first-four-bit-cap22.md) places the four-mark onset at cap 22. Here is a separate lower-cap check that does not search through reachable histories: at caps 18 and 20, only the last three or four exact outer values are needed to find a decision tree of depth at most three. Cap <=16 and odd caps are already excluded by the known parity bit and strictness, or by odd-cap Pascal inversion.

At a common row depth, keep four drivers (x,y,z,w) from the four nested boundary starts. Advance by (|x-y|,|y-z|,|z-w|,w'), with w' in {u,C-u}, where u is the innermost mark. All coordinates are in [0,C-1] because each contains a strict seed. Given the last three outer values r,s,t, invert locally:
```
A in {r+s,r-s},    Y in {s+t,s-t},     B in {A+Y,A-Y}.
```
Here A and Y are the inner y drivers at the first and second of those outer times. B is the z driver at the first time. For every choice W in {u,C-u} at that time the proposed next outer driver is |t-||Y-|B-W||| |, equivalently the explicitly nested absolute value in the replay below. It is a safe overapproximation since independent choices may not share a rooted history.

At cap 18 none of the local triples can require four adaptive digits. At cap 20 there is only one exception up to reflecting u: (r,s,t,u)=(4,3,2,1). Its local values are {0,2,4,6,8,10,14,16}. Its only four-query subfiber obstruction is {0,2,4,8,16}; in particular it would need both 0 and 8. Starting one step earlier with arbitrary bounded hidden y,z and w in {1,19}, the possible predecessor p allowing next value 0 lies in {2,4,10,18}; for next value 8 it lies in {0,6,8,12,14}. The sets are disjoint. Thus an additional single historical outer value resolves the only spurious obstruction. Before four outer entries have been seen, the next value is determined by the four marks.

## Standalone JavaScript replay

```js
function mask(S) { let m=0; for (const x of S) m|=1<<(x>>1); return m; }
const memo=new Map();
function d(m){
 if (!(m&(m-1))) return 0;
 if(memo.has(m)) return memo.get(m);
 let best=10;
 for(let j=0;j<4;j++){
  let b=0;for(let i=0;i<10;i++)if((i>>j)&1)b|=1<<i;
  const x=m&b,y=m^x; if(x&&y)best=Math.min(best,1+Math.max(d(x),d(y)));
 }
 memo.set(m,best);return best;
}
const inv=(a,b,C)=>[a+b,a-b].filter(x=>0<=x&&x<C);
for(const C of [18,20]){
 const hit=[];
 for(let r=0;r<C;r++)for(let s=0;s<C;s++)for(let t=0;t<C;t++)
 for(let u=1;u<=C/2;u++){
  const S=new Set();
  for(const A of inv(r,s,C))for(const Y of inv(s,t,C))
  for(const B of inv(A,Y,C))for(const W of [u,C-u]){
   const x=Math.abs(t-Math.abs(Y-Math.abs(B-W)));
   if(x<C)S.add(x);
  }
  if(d(mask(S))>=4)hit.push([r,s,t,u,[...S].sort((a,b)=>a-b)]);
 }
 const expect=C===18?[]:[[4,3,2,1,[0,2,4,6,8,10,14,16]]];
 if(JSON.stringify(hit)!==JSON.stringify(expect))throw Error("local");
}
const L=[0,2,4,6,8,10,14,16];
if(d(mask(L.filter(x=>x!==0)))>3||d(mask(L.filter(x=>x!==8)))>3)
 throw Error("forbidden pair");
for(let p=0;p<20;p++){
 let S=[];
 for(let b=0;b<20;b++)for(let c=0;c<20;c++)for(const w of [1,19])
   S.push([p,b,c,w]);
 for(const a of [4,3,2]){
  const T=[];
  for(const [x,y,z,w] of S)if(Math.abs(x-y)===a)
    for(const u of [1,19])T.push([a,Math.abs(y-z),Math.abs(z-w),u]);
  S=T;
 }
 const U=new Set(S.map(([x,y])=>Math.abs(x-y)));
 if(U.has(0)&&U.has(8))throw Error("pair");
}
```

This gives a bounded-memory decision method, not just a bound on a full-prefix observer. It concerns the controlled extremal-background model, not the occurrence of the cap or background on primes.
