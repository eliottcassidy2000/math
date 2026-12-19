# Mixed noise: one wrong residue plus one erasure

The [unannounced-noise decoder](https://github.com/eliottcassidy2000/math/blob/e5542a9126fb4060c78d4fe49fa0bccd6c300b56/research/gilbreath-cap-twelve-unannounced-noise-separate-deadlines.md) handles either one wrong residue or two flagged erasures. If the channel may instead use **one wrong residue and one erasure together**, even all 165 reads cannot identify all 32 shapes. The largest subfamily that does admit correction has exactly **28 shapes**, whether or not the starting phase is known.

Two binary words are confusable under this mixed channel iff their Hamming distance is at most three. For distance three, erase one of the differing coordinates and take a common corrupted transcript that disagrees once with each word at the other two coordinates. Any adaptive no-reread sequence can be fed that common transcript, so it cannot distinguish the words either. Conversely once distance is at least four, removing the erased coordinate leaves distance at least three, and radius-one Hamming balls are disjoint.

On the 32 certified [cap-twelve shapes](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), the distance-three graph is exactly four disjoint edges. Two edges use difference support $\{30,31,32\}$ and the other two use $\{132,133,134\}$; their endpoints are disjoint. There are no distances at most two, and no distances at least 162, so doubling the words by their complements adds no cross-phase confusability. Delete one endpoint of each of the four edges, and full source reads correct the mixed noise on the other 28 shapes. Any deletion of fewer than four retains a confusable pair.

One extra *independent reported bit* can instead protect all 32 shapes. For example add the parity of source coordinates 30 and 132 as an extra physical report. It differs across every distance-three edge and lifts the extended code's minimum distance to four. If this parity is computed from the old, already-corrupted reads rather than supplied independently, it cannot help. Repeating a single old coordinate as the extra report likewise does not suffice: no coordinate belongs to both disjoint difference supports. This separates an added measurement from deterministic processing of the same tape.

## Replay

Take the final 32 templates in their wheel enumeration's map A.

~~~js
const W=[...A.values()], E=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++){
 const s=W[i].map((x,k)=>((x^W[j][k])>>1)&1?k:-1).filter(k=>k>=0);
 if(s.length<=3||s.length>=162)E.push([j,i,s]);
}
if(W.length!==32||E.length!==4||new Set(E.flatMap(x=>x.slice(0,2))).size!==8||
 !E.every(([, ,s])=>String(s)==="30,31,32"||String(s)==="132,133,134"))
 throw Error(JSON.stringify(E));
~~~

This is an exact statement about the finite admissible source family, not the probability of prime realization.
