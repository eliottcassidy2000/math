# Exactly 28 optimal lengths in the fixed fourth-row physical frame

The [fixed-frame theorem](https://github.com/eliottcassidy2000/math/blob/e24fd45f2b4e4ef4d17d2fe8bd12d03564e9b056/research/gilbreath-wheel1155-fixed-span625-fourth-row-half-factor-gluing-optimum.md) gives maximum 339,738,624 at start527, span625, endpoint622, and exhibits lengths 173 and 186. Keeping the time index in the same exact antichain proves that the attainable lengths at that global optimum are **every integer from 173 through 200, inclusive, and no other length**. Hence 186 is just one choice within a 28-length plateau; the minimum maximizing length is 173 and the maximum is 200.

The rank/count observation per length is exact: all new vectors at layer t originated at a concrete first four-gap word followed by one common label word of length t; coordinatewise dominated vectors are removed only *within that layer*. Maximization over the final-state positions is therefore unchanged by pruning. At layer t the raw length is t+4. There can be no false span lifts because the retained physical span is between 4 and 625, less than modulus 1155, and a step is at most five. In particular an endpoint wrap would have to advance at least 1155−625>5 to the next kept state; that is impossible. The loop runs until the antichain is empty, so it excludes all omitted lengths, not just near the plateau.

## Replay patch

In the linked exact full upper replay, replace `let A=[...init.values()],best=0;` by:
```js
let A=[...init.values()],best=0,times=[];
```
Replace the update of best in the loop by:
```js
let current=0;
for(let x of A)for(let i of end)current=Math.max(current,x.v[i]);
if(current>best){best=current;times=[];}
if(current===best&&best)times.push(n+4);
```
Then immediately after the upper assertion check:
```js
if(times.join()!==Array.from({length:28},(_,i)=>173+i).join())
 throw Error("optimal-length frontier");
```
The whole method uses the six actual initial four-gap choices, namely 1243,1245,3432,3435,3453,3454. Their first states are distinct. The known fixed-frame lower witnesses and the local compiler remain valid. This classification is about exact discrete wheel fibers, not prime realization. A structural explanation of the whole plateau, for example additive freedom on specific local optimal pieces, is still separate from the exact enumeration.
