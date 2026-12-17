# Fault-tolerant calibration upgrade on the 105-period Gilbreath backgrounds

The [shared-to-separate calibration comparison](https://github.com/eliottcassidy2000/math/blob/6548f8a30740d875deec799a864e4d9407165383/research/gilbreath-common-calibration-shared-to-separate-distance-enumerator.md) identifies 11 additional prescribed bits among the shared background's free coordinates. The normalized shared background has a one-flip upgrade exactly if these eleven match. The flip is at the marked class 12, and the reading at literal 12 still does not change. Thus the audit asks whether an eleven-bit deviation vector is zero; it does not ask for the full background. Its 2^11 patterns are all legal shared-start backgrounds. The fault acts on a report, not the actual background. A pooled XOR of a specified set of deviations counts as one report.

| Input model | Clean distinct-coordinate reads | One wrong, distinct fixed XOR reports | One wrong, only singles and pair XOR |
|---|---:|---:|---:|
| Prospective upgrade of known shared background (11 variables) | 11 | 15 | 18 |
| Test membership in either normalized family, or neither, under their common pins (12 variables) | 12 | 17 | 20 |

In the second row there are the 11 extra pins plus the seam at class 12. A seam on the shared side means a shared background, regardless of the other eleven bits. On the separate side it is legal only if all 11 extra pins match. This is a promised-domain membership test, not arbitrary membership: the pins on which the two families agree are assumed correct.

**Why detection alone forces correction.** With fixed linear reports, some two legal input patterns that differ by any given nonzero vector must be distinguished: in the first row use the zero input as one endpoint, and in the second row use the unique separate corner. Because the reports are linear, their difference is the encoding of that vector. When one report may be wrong, every nonzero encoded vector must have Hamming weight at least three. This forces a full dimension-11 or dimension-12 single-error-correcting code even though the output is only a classification. The Hamming sphere bound rules out 14 and 16 reports, respectively. Conversely select distinct nonzero parity-check columns 1 through 15 in 4 bits or the 17 columns formed by the five coordinate vectors and the 12 data columns in the replay. Keep the power-of-two columns as checks, the others as information. Their syndrome identifies a wrong report and all the physical XOR subsets are distinct. Requiring just individual bits with no reread cannot survive even one wrong report.

**Local tournament dictionary.** Draw the 11 or 12 disputed coordinates plus a pinned reference as vertices. A report on two coordinates is an edge across which the two bits are compared by XOR; a single-bit report uses the reference. With an arbitrary orientation these are marked tournament arcs. Relative to a baseline background, the report word is the cut of its set of changed vertices. Minimum code distance is minimum cut. Every vertex needs degree at least three, including the reference (the cut across all disputed bits). This forces at least 18 or 20 edges. The six-prism attains 18. In the 13-vertex case subdivide its edge 0–1 by vertex 12, then join 12 to 6, attaining 20. A cut splitting the old vertices still has at least the original number of crossing edges; the only other nontrivial cut isolates 12 and has size three. The proof that the six-prism is 3-edge-connected is short: a cut that splits both rings crosses at least four ring edges; if it splits just one ring then two ring edges and at least one rung cross; if it splits neither then a nontrivial cut crosses all six rungs.

```js
const data=[[3,5,6,7,9,10,11,12,13,14,15],[3,5,6,7,9,10,11,12,17,18,20,24]], graphs=[[[0,1],[6,7],[0,6],[1,2],[7,8],[1,7],[2,3],[8,9],[2,8],[3,4],[9,10],[3,9],[4,5],[10,11],[4,10],[5,0],[11,6],[5,11]],[[6,7],[0,6],[1,2],[7,8],[1,7],[2,3],[8,9],[2,8],[3,4],[9,10],[3,9],[4,5],[10,11],[4,10],[5,0],[11,6],[5,11],[0,12],[12,1],[12,6]]];
for(let j=0;j<2;j++){const N=11+j;let a=Infinity,b=Infinity;
 const masks=Array.from({length:4+j},(_,h)=>data[j].reduce((s,x,i)=>s|((x>>h&1)<<i),0));
 if(new Set(masks).size!==masks.length||masks.some(s=>!(s&(s-1))))throw Error('duplicate report');
 for(let t=1;t<1<<N;t++){let c=0,s=0;for(let i=0;i<N;i++)if(t>>i&1){c++;s^=data[j][i];}
  for(;s;s&=s-1)c++;a=Math.min(a,c);
  b=Math.min(b,graphs[j].filter(([u,v])=>((t>>u)^(t>>v))&1).length);
 }if(a!==3||b!==3)throw Error("distance");
}
```

These are certification costs for a normalized periodic calibration, not tests for primality or for Gilbreath's first fold.

## Every mixture of wrong and erased pair reports

For \(t\) wrong reports and \(s\) flagged erasures, the required distance is \(d=2t+s+1\). With only singles and distinct pair XORs on \(N=12\) or \(13\) vertices including the reference, the exact cost is \(\lceil Nd/2\rceil\) for \(2\le d<N\), and impossible from \(d=N\) onward. At \(d=1\) it is \(N-1\), because the graph must be connected. The lower bound for \(d\ge2\) counts degrees. For the upper bound arrange the vertices cyclically, join each to its first \(\lfloor d/2\rfloor\) neighbors on each side, and at odd \(d\) add the indicated farthest chords. The finite cut replay verifies all 23 cases (one representative of each complementary cut). This does not allow two physical reports on the same edge.

```js
function edges(n,d){if(d===1)return Array.from({length:n-1},(_,i)=>[i,n-1]);const r=[],f=Math.floor(d/2);for(let i=0;i<n;i++)for(let k=1;k<=f;k++)r.push([i,(i+k)%n]);if(d%2)for(let i=0;i<Math.ceil(n/2);i++)r.push([i,i+Math.floor(n/2)]);return r;}
function verify(n,d){const r=edges(n,d);if(r.length!==(d===1?n-1:Math.ceil(n*d/2))||new Set(r.map(([x,y])=>x<y?`${x}:${y}`:`${y}:${x}`)).size!==r.length)throw Error("count");let found=n;for(let x=1;x<1<<(n-1);x++){let actual=0;for(const [i,j] of r)actual+=((x>>i)^(x>>j))&1;found=Math.min(found,actual);}if(found!==d)throw Error(`cut:${n},${d},${found}`);}
for(const n of [12,13])for(let d=1;d<n;d++)verify(n,d);
```
