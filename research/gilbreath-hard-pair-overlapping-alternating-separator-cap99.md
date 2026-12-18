# Earliest alternating separators can overlap, but first at cap 99

For the usual two Gilbreath old words A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1), require a shared six-append positive alternating word, odd first, separating at append six. Now insist that the **two extended intervals overlap**, rather than minimizing a disjoint spacing as in the [cap–latency frontier](https://github.com/eliottcassidy2000/math/blob/9aa011b0a24dada6d9850575350d775fad938a1f/research/gilbreath-hard-pair-cap-latency-spacing-frontier.md). An overlapping pair of actual consecutive-prime words must agree on every common gap. Impose that exact agreement as well as all prime wheels on the joined tape.

The minimum cap is **99**. At that cap there are exactly four compatible all-prime-admissible words:
    
    (99,96,93,90,3,2)
    (99,90,99,90,3,2)
    (99,96,99,84,3,2)
    (99,96,95,88,3,2).

In each, A precedes B, the starts differ by **776**, and the sixth echoes are **96 and 94**. The earlier window spans 786, so the overlap consists of three prime sites (the gaps 3 and 2). This is an admissible overlap and not a verified prime occurrence. Under Dickson the joined word can be realized consecutively by assigning distinct auxiliary primes to all unselected internal sites. A literal overlapping separator below this cap cannot have a small-prime exception: it would already have shared five literal steps, so [both starts must exceed 31](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md), while the union has at most 25 sites.

## Proof and replay

For overlapping consecutive windows, let the later start be the s-th subsequent prime of the earlier window. Then 1≤s≤12 and the earlier gap word beginning at index s equals the initial segment of the later one. The two old words and probe parities restrict s to 8 or 10 (on either ordering), with s=12 reserved for the separate single-site contact case. Separation at the sixth echo requires the first half-gap to be ≥5 by the [sixth-echo law](https://github.com/eliottcassidy2000/math/blob/256e29e7336ca885bf43a9d8c4bb49d4c028d016/research/gilbreath-hard-pair-four-literal-appends-and-six-output.md).

For positive-length overlap at s=8,10 the forced suffix of the probe is the initial 12−s letters of the later old word. The remaining s−6 free entries can be enumerated by residues mod 3,5,7 independently. CRT gives a residue mod 105 for each entry. Parity gives a single class mod 210; at cap ≤99 only its least positive representative need be considered (with first entry ≥5). The 7-wheel rules out both orders with B earlier, before the cap is even imposed. The remaining wheels are checked directly.

```js
const A=[1,2,1,2,3,1],B=[3,2,1,2,3,1],P=[3,5,7,11,13,17,19,23];
const good=(w,p)=>{let j=0,S=1;for(const x of w){j=(j+x)%p;S|=1<<j;}return S!==(1<<p)-1;};
const join=(t,u,s,W)=>t.concat(W,u.concat(W).slice(12-s));
function res(t,u,s,p){
 const R=[];
 for(let m=0;m<p**(s-6);m++){
  let z=m; const w=Array.from({length:s-6},()=>{const x=z%p;z=Math.floor(z/p);return x;});
  const W=w.concat(u.slice(0,12-s));
  if(good(join(t,u,s,W),p))R.push(w);
 }
 return R;
}
const F=(a,x)=>[Math.abs(x-a[0]),...a.slice(1).map((y,i)=>Math.abs(y-a[i]))], out=[];
for(const s of [8,10])for(const [t,u,sign] of [[A,B,1],[B,A,-1]]){
 const [X,Y,Z]=P.slice(0,3).map(p=>res(t,u,s,p));
 for(const a of X)for(const b of Y)for(const c of Z){
  const w=a.map((x,i)=>{let z=(70*x+21*b[i]+15*c[i])%105;
    while(z<(i===0?5:1)||z%2!==1-i%2)z+=105;return z;});
  if(Math.max(...w)>99)continue;
  const W=w.concat(u.slice(0,12-s));
  if(P.slice(3).every(p=>good(join(t,u,s,W),p))){
   const d=sign*2*t.concat(w).reduce((n,x)=>n+x,0);
   if(s!==10||d!==776||String([A,B].map(x=>W.reduce(F,x)[5]))!=="96,94"||Math.max(...W)!==99)
    throw Error([s,d,W]);
   out.push(W.join(","));
  }
 }
}
if(out.length!==4)throw Error(out);
```

This exact threshold concerns **overlap in at least two prime sites**. The s=12 endpoint-only case is a separate contact condition, not included in the cap-99 claim. The cap-10 admissible disjoint separator and the cap-99 overlapping separator price different tasks.
