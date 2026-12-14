# One-hot Gilbreath depth 42: exact prime exchange at caps 11 and 12

In normalized gap digits (g_i=(p_{i+1}-p_i)/2-1), call a digit hot when it is at least 4. Use (Dg_i=|g_{i+1}-g_i|). A word survives a wheel if the prefix sums of its (g_i+1), including zero, miss at least one residue at each tested odd prime. These are exactly the wheel constraints for a start translation; the factor 2 does not change the covered residues. Hexadecimal `a,b,c` denote 10,11,12.

**Result.** For words with at most one hot digit, the first wheel-forced binary depth is 42 at both caps. The exact families of sufficient odd-prime test sets at that depth are
- cap 11: contain (3,5,7,11,19) and at least one of (13,17);
- cap 12: contain (3,5,7,11,19) and either (13) or both (17,23).

The two caps thus share the depth but not the redundancy of the sieve. Adding one to the hot cap creates precisely four additional orientation-sensitive bad words whose full veto set is ({13,23}); these were missed by the old alternative based on 17 alone. This is a computer-assisted finite classification. It extends [caps seven through ten](https://github.com/eliottcassidy2000/math/blob/632922982b136117611fb77d4419f956adccd07b/research/fermat_gilbreath_one_hot_wheel_exact_caps_7_to_10_20261214.md).

## Certificates

An apex at least 2 implies at least one parent apex at least 2, since both parents have nonnegative entries. Recurse on its left prefix when hot at its apex, and otherwise on its right suffix; reverse those steps starting at every width-five apex at least 2. This visits a word once, with a prepend allowed only if the resulting left prefix is binary. Reject when any tested residue mask fills; a passing word's subwords also pass that wheel. Cap the raw digits and count hot sites throughout. The final literal checks reconstruct the absolute-difference triangle and every prefix residue set. At width 43 there are only 44 endpoint offsets, so no prime greater than 43 can exhaust residues.

Singleton-veto witnesses at cap 11 (hence also 12), all apex 2:

- 3: `1212002230123010323200401012323212102002303`
- 5: `22022213101232131010102122222021220222a3101`
- 7: `2210120212220222120212220222120222b21202120`
- 11: `010132212231312310213212012321012321b223221`
- 19: `123210122021312310213212223210123210b212022`

After those five mandatory primes the remaining bad words have these complete veto sets. Counts include both orientations.

| Exact veto set | Cap 11 | Cap 12 | A cap-12 example |
|---|---:|---:|---|
| 13,17,23 | 62 | 82 | `1013212232131232123212223210120212c21202122` |
| 13,17 | 8 | 16 | `21012321312321013212223212321010b2120212223` |
| 13,17,23,31 | 2 | 2 | `32122321312321013212223212321010b2120212223` |
| 13,23 | 0 | 4 | `0132101232131231313212220221232101c21232122` |

The `13,17` edge gives the cap-11 exchange. At cap 12 the new `13,23` edge adds a second constraint; the other edges contain one already enforced. At depth 41, the complete admissible bad-word bank has four words at cap 11 and six at cap 12 (all apex 2):

- `0123210122021312310213212223210123210b2120` (cap 11)
- `012322123213123131321223221232101c21202101` (cap 12)
- `0123210122021312310213212223212321010b2120` (cap 11)
- `0212b0101232123222123120132131202210123210` (cap 11)
- `0212b0123210123222123120132131202210123210` (cap 11)
- `10120212c101232122322123131321312321223210` (cap 12)

A nonbinary depth-41 witness forces a nonbinary cell at every lower depth in its own triangle. If a string of actual consecutive prime gaps above 43 obeys the cap and has at most one hot digit in each width-43 window, its whole normalized row is binary at depth 42, and stays binary at later depths wherever the cones stay in the strip. At depth 41 sharpness is for admissible words. Simultaneous prime realization follows conditionally from Dickson's conjecture after fixing proper compositeness obstructions at every intervening offset with fresh CRT primes. There is no claim of unconditional attainment or of cooling the prime-3 edge.

## Node.js replay

```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37,41,43].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w===W){onHit(txt);return;}
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}

const P=[3,5,7,11,19];
function check(w,H,D,ex){
 if(w.length!==D+1||[...w].filter(c=>parseInt(c,16)>=4).length>1||
    [...w].some(c=>parseInt(c,16)>H))throw Error(w);
 const [v,e]=actual(w);
 if(v<2||String(e)!==String(ex))throw Error(w);
}
for(const [p,w] of [[3,"1212002230123010323200401012323212102002303"],[5,"22022213101232131010102122222021220222a3101"],[7,"2210120212220222120212220222120222b21202120"],[11,"010132212231312310213212012321012321b223221"],[19,"123210122021312310213212223210123210b212022"]])check(w,11,42,[p]);
const predecessors={"11":["0123210122021312310213212223210123210b2120","0123210122021312310213212223212321010b2120","0212b0101232123222123120132131202210123210","0212b0123210123222123120132131202210123210"],"12":["0123210122021312310213212223210123210b2120","012322123213123131321223221232101c21202101","0123210122021312310213212223212321010b2120","0212b0101232123222123120132131202210123210","0212b0123210123222123120132131202210123210","10120212c101232122322123131321312321223210"]};
for(const [H,expected] of [[11,{"13,17,23":62,"13,17":8,"13,17,23,31":2}],[12,{"13,17,23":82,"13,17":16,"13,17,23,31":2,"13,23":4}]]){
 const g={},pre=[];
 scan(H,1,42,P,w=>{const [a,e]=actual(w);if(a<2)throw Error(w);g[e]=(g[e]||0)+1;});
 for(const k of new Set([...Object.keys(g),...Object.keys(expected)]))
  if(g[k]!==expected[k])throw Error(JSON.stringify({H,g,expected}));
 scan(H,1,41,P,w=>{if(!actual(w)[1].length)pre.push(w);});
 if(String(pre.sort())!==String(predecessors[H].sort()))throw Error(JSON.stringify({H,pre}));
 console.log({H,g,pre});
}
```
