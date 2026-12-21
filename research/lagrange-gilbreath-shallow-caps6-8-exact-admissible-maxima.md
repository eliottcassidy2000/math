# Shallow binary entry at caps 6, 7, 8: exact all-wheel maxima

**FINITE-EXACT; prime realization conditional.** A positive half-gap word with neighboring differences at most one is admissible when its twice-cumulative sums omit a residue modulo every prime. Extend the [caps 4 and 5 computation](https://github.com/eliottcassidy2000/math/blob/6d07b61e49bb6f1df78486e730eb87ce044ff28a/research/hardy-gilbreath-shallow-caps4-5-all-wheels-sharp.md):
```
cap   exact length   optimal words up to reversal    spans of representatives
6         32                       2                  222, 222
7         33                       3                  236, 236, 260
8         57                       1                  636
```
At cap 8, the wheel through 13 permits 93 gaps, through 17 permits 73, and through 19 permits 59. All ten 59-gap words and all 52 length-58 words through 19 are excluded by 23. At length 57, exactly two of 126 oriented words survive, and they are reverses of each other. The surviving word has exactly one missing offset residue at each of 17, 19, 23 and 29.

## Representatives

```
6  12343323454543234323334323454566
6  12343323454543234323343323454566
7  765433234545432343233433234545667
7  123433234545432343233343234545667
7  123433234545432343233433234545667
8  566678787876654566765432345676654566787876654543323456787
```
Each digit is one half-gap. A prime greater than the number of marked sites cannot be fully covered by that site's residues, so the exact survivor check uses only finitely many primes even though it proves all-wheel admissibility.

## Exact replay

The state is the most recent endpoint residue and the last half-gap. The DFS computes longest suffix length and throws on cycles, then emits all words of each required length, not just the longest continuations. The wheel through 19 is used to narrow cap 8 first, then direct offset tests enforce the remaining primes. The two-stage method avoids constructing the much larger product through 23. For actual consecutive primes above the largest tested wheel prime, admissibility is necessary because any covered residue would force a marked prime to be a small prime itself. Conditional on the prime-tuples conjecture, each witness can be made consecutive by prescribing one large CRT divisor at every unmarked offset as in the cap-4/5 proof. No such prime occurrence is asserted here and this does not address deeper cooling.

```js
function run(B,P,lengths){
 const Q=P.reduce((a,b)=>a*b,1),good=new Uint8Array(Q).fill(1);
 for(const p of P)for(let i=0;i<Q;i+=p)good[i]=0;
 const D=new Int8Array(Q*(B+1)).fill(-1);
 function grow(r,g){
  const i=r*(B+1)+g;if(D[i]===-2)throw Error('cycle');if(D[i]>=0)return D[i];
  D[i]=-2;let z=0;
  for(let h=Math.max(1,g-1);h<=Math.min(B,g+1);h++){
    const t=(r+2*h)%Q;if(good[t])z=Math.max(z,1+grow(t,h));
  }
  if(z>127)throw Error('integer range');return D[i]=z;
 }
 let top=0;const roots=[];
 for(let r=0;r<Q;r++)if(good[r])for(let g=1;g<=B;g++){
  const t=(r+2*g)%Q;if(!good[t])continue;
  const z=1+grow(t,g);top=Math.max(top,z);
  if(lengths.length&&z>=Math.min(...lengths))roots.push([t,g,z]);
 }
 const hist=[];
 for(const target of lengths){
  const S=new Set;
  function emit(r,g,w){
   if(w.length===target){S.add(w);return;}
   for(let h=Math.max(1,g-1);h<=Math.min(B,g+1);h++){
    const t=(r+2*h)%Q;if(good[t]&&w.length+1+grow(t,h)>=target)emit(t,h,w+h);
   }
  }
  for(const [t,g,z] of roots)if(z>=target)emit(t,g,''+g);
  const A=[...S].filter(w=>{
   const v=[0];for(const h of w)v.push(v.at(-1)+2*Number(h));
   return [17,19,23,29,31,37,41,43,47,53,59].every(p=>new Set(v.map(x=>x%p)).size<p);
  });
  if(A.some(w=>!A.includes([...w].reverse().join(''))))throw Error('reversal');
  hist.push([target,S.size,A.length]);
 }
 return [top,hist];
}
const p=[3,5,7,11,13],q=p.concat(17);
const z=[run(6,p,[32]),run(7,p,[33]),run(8,p,[]),run(8,q,[]),run(8,q.concat(19),[59,58,57])];
if(JSON.stringify(z)!=='[[32,[[32,4,4]]],[33,[[33,8,6]]],[93,[]],[73,[]],[59,[[59,10,0],[58,52,0],[57,126,2]]]]')throw Error('census');
```
