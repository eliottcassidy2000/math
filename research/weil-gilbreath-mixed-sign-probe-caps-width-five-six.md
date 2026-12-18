# Exact mixed-sign probe caps at Gilbreath widths five and six

This extends the [mixed-sign width-three and width-four census](https://github.com/eliottcassidy2000/math/blob/de429355dbc624cb43c755764d2bfed225d23113/research/gilbreath-mixed-sign-boundary-probe-exact-small-caps.md), and uses the [exact two-boundary state](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md). Width k, height box [0,H]. Fix a common positive integer drive, read the last coordinate after each of 2k−2 updates and at time zero, and require distinct boundary pairs to give distinct reads. Comparing signs may depend on the state. Minimize the largest of the first k−1 entries; no later entry can reach the read wall at this horizon.

| Width | H | Required residues | Exact cap | First useful probes | Drives tested before and including success |
|---|---|---|---|---|---|
| 5 | 2 | none | 11 | (11,2,11,9) | 13550 |
| 5 | 3 | none | 13 | (11,13,2,11) | 25750 |
| 5 | 3 | odd,even,odd,even | 17 | (17,4,5,8) | 4700 |
| 6 | 2 | odd,even,odd,even,odd | 17 | (17,10,7,10,17) | 44325 |
| 6 | 3 | odd,even,odd,even,odd | 19 | (19,14,1,12,5) | 78353 |

These are exact for fixed drives at this horizon only. No claim is made about adaptive caps, a longer horizon, or actual prime gaps. The corresponding all-left caps for H=3 and the required alternating residues are 690 and 3561 respectively, using the earlier [sharp chamber formula](https://github.com/eliottcassidy2000/math/blob/d34e2903cd225d7d24894e961a879e6cc8abe693/research/weil-gilbreath-two-boundary-sharp-left-chamber-drive.md). The [Delannoy analysis](https://github.com/eliottcassidy2000/math/blob/1b7cf113413ff0cd12f6bc4cdd6eef4accbe2980/research/littlewood-gilbreath-probe-delannoy-fermat-quotients.md) explains the exponential growth of that chamber formula, not of these mixed-sign minima.

### Exhaustion and replay

One representative for each exact boundary pair suffices because all drives have identical reads within a class. At t<k the output is the old right edge. The only variable part of the word is the k−1 touched outputs from t=k through 2k−2. Check for an injective key consisting of the old right edge and the touched outputs, over all class representatives. The program iterates each legal drive once, in increasing maximum entry. A retained counterexample is only a shortcut: any candidate that passes the shortcut still goes through the full injectivity test. All serialized keys in this replay are below 2^53, and absolute differences preserve the ambient height bound max(H,capMax).

```js

function find(k,H,p,capMax){
 const a=[],right=[];
 const ids=new Map(),rg=new Map();
 const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 for(let i=0;i<(H+1)**k;i++){
 let s=Array.from({length:k},(_,j)=>Math.floor(i/(H+1)**j)%(H+1)),q=s,L=[],R=[];
 while(q.length){L.push(q[0]);R.push(q.at(-1));q=diff(q);}
 let u=R.join(),v=L.join();if(!rg.has(u))rg.set(u,rg.size);const rr=rg.get(u);
 // Only one representative per exact two-boundary state.
 if(ids.has(u+"/"+v))continue;ids.set(u+"/"+v,ids.size);a.push(s);right.push(rr);
 }
 let w=[],tests=0,x=new Uint16Array(k-1),bm=capMax+1,mem=new Int32Array(k);
 function run(i){for(let j=0;j<k;j++)mem[j]=a[i][j];let o=0;
 for(let t=0;t<2*k-2;t++){
  for(let j=k-1;j>=1;j--)mem[j]=Math.abs(mem[j-1]-mem[j]);
  mem[0]=Math.abs((x[t]??1)-mem[0]);
  if(t>=k-1)o=bm*o+mem[k-1];}return o;}
 const B=bm**(k-1);
 function ok(){tests++;for(const [i,j] of w)if(run(i)===run(j))return false;
  let seen=new Map();for(let i=0;i<a.length;i++){const q=B*right[i]+run(i);if(seen.has(q)){w.push([i,seen.get(q)]);return false;}seen.set(q,i);}return true;
 }
 for(let c=1;c<=capMax;c++){
  function go(j,top){if(j===k-1)return top&&ok();for(let y=p<0?1:((p>>j)&1)?1:2;y<=c;y+=p<0?1:2){x[j]=y;if(go(j+1,top||y===c))return true;}return false;}
  if(go(0,false))return {k,H,p,c,x:Array.from(x),tests,witnesses:w.length,classes:a.length}
 }
 return {k,H,p,excluded:capMax,tests,witnesses:w.length,classes:a.length};
}

for (const [k,H,p,C,want] of [[5,2,-1,25,11],[5,3,-1,30,13],[5,3,5,30,17],[6,2,21,25,17],[6,3,21,25,19]]) {
  const r=find(k,H,p,C);
  if (r.c!==want) throw Error(JSON.stringify(r));
  console.log(r);
}
```

Three archive tests: the [physical square observer](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/gilbreath-physical-square-reads-exact-gram-observer.md) shows why digesting named reads as a Gram shadow can lose a signed distinction; [ordered gap observers](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/disjoint-alias-exchanges-and-ordered-gap-observers.md) motivate retaining output time in the key; the [sharp single-fold charge](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/concepts/guarded-computation/gilbreath-fold-charge-sharp-binomial.md) separates a cost for a signed formula from the cost of a full observer whose signs can vary. The [cap-two barrier and actual breach examples](https://github.com/eliottcassidy2000/math/blob/5b199d5c2b19f950189057030b7382ca70cf121e/research/weil-gilbreath-cap-two-exact-observer-and-first-breach.md) explain why a very small bounded alphabet may genuinely lose parts of the state, not just be a numerically weak test.
