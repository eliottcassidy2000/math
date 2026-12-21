# One absolute composite guard for the eight-gap startup

[The eight-gap span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) certifies all million-panel prefixes from prime 211 using only a span cap and the old edge. Its startup proof uses the full wheel {3,5,7}. The wheel at 7 can be replaced by a **single absolute exclusion: no marked endpoint equals 49**. No exact endpoint equality or individual gap is needed.

After wheel {3,5}, there are exactly **five** bad tapes at the 45 startup prefixes. They occur only at 19, 43, 47. Here are their absolute endpoints and the first bad append number (1-based):

| Start | Eight endpoints | First bad append |
|---|---|---:|
| 19 | 29, 31, 37, 41, 43, 47, 49, 53 | 1 |
| 43 | 47, 49, 53, 67, 71, 73, 77, 79 | 4 |
| 43 | 47, 49, 61, 67, 71, 73, 77, 79 | 3 |
| 47 | 49, 53, 67, 71, 73, 77, 79, 83 | 3 |
| 47 | 49, 61, 67, 71, 73, 77, 79, 83 | 2 |

Their endpoint-set intersection is exactly {49}. Thus zero additional exclusions fail and 49 is the unique optimal one-point exclusion, within this baseline model. All five tapes already attain the recorded endpoint span exactly. In a different coordinate system, using only rank-specific mod-7 guards, the violation masks are {7}, {2,7}, {1,6} on the three start primes respectively, with multiplicities 1,2,2. The unique minimum uniform banks are {1,7} and {6,7}. If the prefix is known one can check only rank 7 at 19 and 43 and only rank 1 or 6 at 47.

**Arithmetic geometry.** The exact half-gap simplex uses positive integer increments; cumulative summation is an integer-unimodular change of variables. In cumulative coordinates the hyperplanes for a global wheel are coordinate residue families, but a fixed composite instead removes the union of slices where any coordinate equals that one absolute integer. For the five exceptional points, those slices occupy three different ranks but they all refer to the same absolute vertex. This is a concrete reason to compress by shared absolute site before choosing independent lane guards. It only handles the finite startup of the eight-append test; it does not show that the later span criterion renews on the infinite prime tape.

## Exact replay

```js
const p=[];
for(let x=3;x<=300;x+=2){
  let ok=true;
  for(let d=3;d*d<=x;d+=2)if(x%d===0){ok=false;break}
  if(ok)p.push(x);
}
function append(E,x){
  const r=[x];
  for(const a of E){x=Math.abs(x-a);r.push(x)}
  return r;
}
let edge=[],bad=[];
for(let n=0;n<=44;n++){
  const P=p[n],T=p[n+8],W=[];
  if(n)edge=append(edge,(P-p[n-1])/2);
  for(let x=P+2;x<=T;x+=2)
    if([3,5].every(q=>x===q||x%q!==0))W.push(x);
  function walk(i,last,E,tape,bottom){
    if(tape.length===8){
      if(bottom.some(v=>v>1))bad.push({P,ls:tape,bs:bottom});
      return;
    }
    for(let j=i;j<=W.length-(8-tape.length);j++){
      const x=W[j],F=append(E,(x-last)/2);
      walk(j+1,x,F,tape.concat(x),bottom.concat(F.at(-1)));
    }
  }
  walk(0,P,edge,[],[]);
}
const intersection=bad[0].ls.filter(x=>bad.every(b=>b.ls.includes(x)));
if(JSON.stringify(bad)!=="[{\"P\":19,\"ls\":[29,31,37,41,43,47,49,53],\"bs\":[2,2,0,1,1,1,1,1]},{\"P\":43,\"ls\":[47,49,53,67,71,73,77,79],\"bs\":[0,0,0,2,1,1,1,1]},{\"P\":43,\"ls\":[47,49,61,67,71,73,77,79],\"bs\":[0,0,2,0,1,1,1,1]},{\"P\":47,\"ls\":[49,53,67,71,73,77,79,83],\"bs\":[0,0,2,1,1,1,1,1]},{\"P\":47,\"ls\":[49,61,67,71,73,77,79,83],\"bs\":[0,2,0,1,1,1,1,1]}]"||intersection.join()!=="49")
  throw Error("census mismatch");
console.log({bad,intersection});
```
