# Half-gap cap four saturates at binary row four: 38, 38, 40

Extend [the depth-two wheel certificate](https://github.com/eliottcassidy2000/math/blob/9f51a71c014262fa6414fee68040e19c86ac65ee/research/gauss-gilbreath-cap-shallow-binary-depth-wheel-maxima.md). At raw half-gap cap four, the exact all-wheel maxima with row 2, 3, or 4 binary are respectively **38, 38, 40**. Even dropping the binary condition cannot exceed 40. All-wheel here means admissible prime-site offsets, not a claim that actual consecutive primes realize a witness.

Write a site as 2v+1 and enumerate survivors of the odd-prime wheel through 19. Each single survivor gap greater than four is a barrier: skipping survivors cannot bridge it. There are 20 stretches long enough for a 38-gap candidate, with maximum 40 gaps. On just those stretches, enumerate the paths that can still reach 38 gaps, remembering the most recent D right-edge values. Reject if the next output of row D exceeds one. Rows two and three admit no path of 39 or 40 gaps. Row four admits 40, with a witness passing every further prime. It suffices to check primes at most 41 since there are at most 41 vertices. Passing mod 2 is automatic for odd sites.

```js
let Q=1,V=[0];
for(const p of [3,5,7,11,13,17,19]){
 const U=[];
 for(let k=0;k<p;k++)for(const x of V){
  const t=x+k*Q;
  if((2*t+1)%p)U.push(t);
 }
 V=U; Q*=p;
}
// Rotate at a verified barrier before unwrapping the periodic wheel.
const cut=V.findIndex((x,i)=>i>0&&x-V[i-1]>4);
if(cut<0)throw Error("no barrier");
V=V.slice(cut).concat(V.slice(0,cut).map(x=>x+Q));
let runs=[],cap=0;
for(let i=0;i<V.length;){
 let j=i+1;
 while(j<V.length&&V[j]-V[j-1]<=4)j++;
 cap=Math.max(cap,j-i-1);
 if(j-i>=39)runs.push(V.slice(i,j).map(x=>x-V[i]));
 i=j;
}
if(cap!==40||runs.length!==20)throw Error("wheel");
for(const [D,expected] of [[2,38],[3,38],[4,40]]){
 let best=37,w=null;
 for(const a of runs){
  function visit(i,tail,history){
   const len=history.length-1;
   if(len>best){best=len;w=history;}
   if(len+(a.length-1-i)<=best)return;
   for(let j=i+1;j<a.length&&a[j]-a[i]<=4;j++){
    const next=[a[j]-a[i]];
    for(let k=0;k<tail.length;k++)next.push(Math.abs(next[k]-tail[k]));
    if(next[D]>1)continue;
    visit(j,next.slice(0,D),[...history,a[j]]);
   }
  }
  for(let i=0;i<a.length-37;i++)visit(i,[],[a[i]]);
 }
 if(best!==expected||!w||[3,5,7,11,13,17,19,23,29,31,37,41].some(
      p=>new Set(w.map(x=>x%p)).size===p))throw Error("depth or witness");
 console.log(D,best,w);
}
```
Thus row four removes the last binary obstruction at cap four, just as it did at cap three, but row three has a plateau. The ratio 38/40 is finite wheel geometry, not an infinite cooling law.
