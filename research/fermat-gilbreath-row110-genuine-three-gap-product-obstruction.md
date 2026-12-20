# Three coarse gap changes can break the row-110 seed when every pair is safe

Take the first 262,144 actual prime half-gaps after prime 3 through 3,681,151. As in [the exact-read obstruction note](https://github.com/eliottcassidy2000/abstract-structures/blob/849784d24f3444009f58ed9873c613608fc3b17d/abstract-concepts/gilbreath-row110-online-query-obstructions.md), keep 1 and 2 exact, and otherwise keep four-wide band and parity. Treat those choices as an independent product. The two-site obstruction program [asks about higher-order changes](https://github.com/eliottcassidy2000/math/blob/fe2325339f3ebb7bc04c5e6e9d1614b3f5f1e087/research/heraclitus-gilbreath-row110-adaptive-query-two-site-obstructions.md).

**A minimal triple.** Leave just these three raw choices uncertain (zero-based indices):
| raw index | observed half-gap | other allowed value |
|---:|---:|---:|
| 149674 | 5 | 3 |
| 149681 | 5 | 3 |
| 149686 | 3 | 5 |

Every proper subset of the three changes leaves the *entire integer row 110* unchanged, not just its parity or cap. Changing all three changes exactly one cell in that row: odd index 149627 changes **0 to 2**, so even the odd binary lane fails. All eight completions retain the earlier leading wall through row 110, since an initial change at index 149674 cannot enter those leading cones. This is a three-site minimal bad support for the product model. A graph of bad pairs for that model has no edge on its three vertices; it cannot represent the failure. The seed-cell difference on this switch cube is exactly the integer monomial 2e_1e_2e_3, so every first- and second-order difference at the actual completion vanishes.

**Not a prime-compatible alternative.** The three edits lower the prefix span by 4 in ordinary prime coordinates. Already the first edited excursion proposes 2,010,579 = 3 × 670,193 as a prime. Hence either the exact endpoint or the test at 3 defeats this witness. In contrast, [the full fixed 47-wheel fixture](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md) retains a unique endpoint and its integer bad-support selector genuinely has only four minimal pairs. There is no contradiction: the independent-product and wheel-linked observation models have different admissible alternatives.

**Replay.** The changed output positions at depth 110 lie between 149674−110 and 149686. Their entire backward intervals fit into the finite crop in the code, so an exact replay of eight crops proves the statement about the whole row. A witness search checked 80,477 candidate triples around designated active regions after rejecting any with a singleton or pair changing the seed. This is not a full triple census or a new global read-count optimum.

```js

const N=262144,D=110,S=new Uint8Array(3700000),P=[];
for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}
if(P.at(-1)!==3681151)throw Error(P.at(-1));
const G=Int16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2), J=[149674,149681,149686],from=[5,5,3],to=[3,3,5];
if(J.some((j,k)=>G[j]!==from[k]))throw Error("misaligned");
const start=J[0]-D,end=J.at(-1)+D,section=G.slice(start,end+1);
function fold(a){for(let t=0;t<D;t++)for(let j=0;j<a.length-t-1;j++)a[j]=Math.abs(a[j+1]-a[j]);return a.slice(0,a.length-D);}
const base=fold(section.slice());let tally=[];
for(let m=0;m<8;m++){
 const t=section.slice();for(let k=0;k<3;k++)if(m&(1<<k))t[J[k]-start]=to[k];
 const a=fold(t);const changes=Array.from(a).flatMap((v,k)=>v!==base[k]?[[k+start,base[k],v]]:[]);
 if(JSON.stringify(changes)!==(m===7?"[[149627,0,2]]":"[]"))throw Error([m,changes]);tally.push(changes.length);
}
let root=G.slice(0,D+1);for(let t=0;t<=D;t++){if(root[0]>1)throw Error("root");root=root.slice(1).map((v,j)=>Math.abs(v-root[j]));}
let v=P[J[0]+1];const changed=[v];for(let j=J[0];j<=J.at(-1);j++){let k=J.indexOf(j);v+=2*(k<0?G[j]:to[k]);changed.push(v);}
if(changed[2]!==3*670193||changed.at(-1)!==P[J.at(-1)+2]-4)throw Error("wheel or endpoint");
return {tally,target:149627};
```
