# Every wheel-admissible hidden position shadows a true prime window in the four-gap chart

[Euclid's four-gap chart](https://github.com/eliottcassidy2000/abstract-structures/blob/6e001e7a807663023f62502e30365d05a3b9d2a8/abstract-concepts/gilbreath-cap-three-feedback-reading-threshold.md#actual-consecutive-primes-three-reads-versus-four) and [Neményi's eleven masked shadows](https://github.com/eliottcassidy2000/math/blob/6c3f1cfb642008edd788c24376fcad1c01366d86/research/nemenyi-gilbreath-four-gap-all-masks-hide-one-skip.md) distinguish readout of an interior apex from true adjacency. In the same chart, the hidden prime's exact address can be prescribed: every wheel-admissible address in every mask has a true/one-skip pair with identical start mod 210. There are exactly 82 such mask/address types. No other type can occur above 7.

For a four-bit mask x take the four even gaps 6+2(j mod 2)+4x_j, j=0,…,3, and the five visible offsets given by their partial sums including zero. A type (x,k,h) has extra offset h from the left endpoint of gap k, with h positive even and strictly smaller than that gap. Checking the six offsets against 3,5,7 gives the following admissible local offsets; columns are gaps 1 through 4.

| Mask | 1 | 2 | 3 | 4 |
|---:|---|---|---|---|
|3|6|2,6,8|none|2|
|4|2|6|6|2,6|
|5|4,6|2,6|4,6|2,6|
|6|4|4,6,10|4,6|2,6|
|8|2|6|none|4,6,10|
|9|4,6|6|none|4,6,10|
|10|4|2,4,8,10|2|2,4,6,10|
|11|4,6|2,6,8|2|2,6,8|
|12|2|2,6|4,6|2,6,8|
|13|4,6|2,6|4,6|2,6,8|
|14|4|4,6,10|4,6|2,6,8|

All 82 have witnesses below eight million. Only three of the 44 mask/gap pairs exclude a skip by gap address alone: masks 3,8,9 in the third gap. The table is finer than that gap-only test, but the entire difference triangle still cannot distinguish any of these 82 shadows from its paired true window, even with the start's mod-210 phase. No distributional claim, uniform prime-gap bound, or prime-2 wall result follows.

## Reproducible certificate

This enumerates prime windows in order, grouping by visible mask and initial phase. For a skipped type it starts with **six consecutive primes**, then deletes the specified interior one. Hence a successful record verifies that there is exactly one omitted prime, not merely that the named integer is prime. True windows use the first five consecutive primes. The replay computes the smallest pair it reaches by grouping order for each key, but no minimality claim is needed.

```js
const N=8_000_000, C=new Uint8Array(N+1), P=[];
for(let p=2;p*p<=N;p++)if(!C[p])for(let q=p*p;q<=N;q+=p)C[q]=1;
for(let p=11;p<=N;p+=2)if(!C[p])P.push(p);
const possible=new Set, groups=new Map;
for(let x=0;x<16;x++){
  let o=[0];
  for(let j=0;j<4;j++)o.push(o[j]+6+2*(j&1)+4*((x>>j)&1));
  for(let k=0;k<4;k++)for(let h=2;h<o[k+1]-o[k];h+=2)
    if([3,5,7].every(p=>new Set([...o,o[k]+h].map(n=>n%p)).size<p))
      possible.add([x,k,h].join(":"));
}
for(let i=0;i+5<P.length;i++)for(let k=-1;k<4;k++){
  const q=P.slice(i,i+(k<0?5:6)); let h=0;
  if(k>=0){h=q[k+1]-q[k];q.splice(k+1,1);}
  let x=0;
  for(let j=0;j<4;j++){
    const d=q[j+1]-q[j]-6-2*(j&1);
    if(d!==0&&d!==4){x=-1;break;}
    x|=(d/4)<<j;
  }
  if(x<0)continue;
  const key=x+":"+q[0]%210;
  if(!groups.has(key))groups.set(key,new Map);
  const g=groups.get(key), tag=k+":"+h;
  if(!g.has(tag))g.set(tag,q[0]);
}
const paired=new Map;
for(const [key,g] of groups)if(g.has("-1:0")){
  const x=key.split(":")[0];
  for(const [kh,p] of g)if(kh!=="-1:0"&&!paired.has(x+":"+kh))
    paired.set(x+":"+kh,[g.get("-1:0"),p]);
}
if(possible.size!==82||paired.size!==82||[...possible].some(k=>!paired.has(k)))throw Error("type mismatch");
console.log([...paired].sort((a,b)=>a[0].localeCompare(b[0])));
```
