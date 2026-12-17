# How many unmarked eta gaps survive one fault?

Use [Erdős's two consecutive eta gap inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md), for consecutive primes above 3 below 2⁶⁴. A probe here reveals one entry of the first eta-difference row; the queried entries are consecutive and have known relative positions, not absolute prime index. The target is the entire associated prime block.

- **One flagged erasure:** four consecutive probes are necessary and sufficient.
- **One arbitrary wrong entry:** five to six consecutive probes. Six suffice throughout the 64-bit range. Five suffice if both candidates start at most 740,772. Any remaining five-probe ambiguity must be an alternating three-gap alias with one common nonunit ratio of ordinary gap lengths.
- More generally, 2(2e+f)+2 consecutive probes suffice for e wrong entries and f flagged erasures.

## Proof and sharp obstruction at four probes

Agreement between two different prime blocks cannot occur at adjacent probe positions: those two readings fix the middle triple and its relative position, and hence the whole consecutive block. Thus a run of m probes has at most ceil(m/2) agreements for different blocks and distance at least floor(m/2). Any distance >2e+f suffices. In particular four probes correct one erasure, and six correct one wrong entry.

Here are two actual consecutive five-prime blocks, with the indicated eta gaps:
```
46567,46573,46589,46591,46601  ->  (23285,62108,7765,38830)
23279,23291,23293,23297,23311  ->  (23285, 3882,7765,27188)
```
They agree on positions 1 and 3. Their first three reports after erasing the second entry coincide; their four reports admit a common transcript with one substitution on each side. This demonstrates both lower bounds within the stated finite range.

## Three alternating agreements

With five probes a bad pair must agree at positions 1,3,5, the only independent triple in a five-site path. For a skip-one pair of observations write the ordinary gaps as g,h,e. If P is the first endpoint, the two observations in squared units are A=g(2P+g), B=e(2P+2g+2h+e). Therefore B−(e/g)A=e(g+2h+e), between 0 and 4G² under a gap cap G. Two candidate local ratios differ by at least 4/(gu), because the ordinary gaps are even. Comparing their equations forces **both** starts at most G³/2 if ratios differ. This applies to either pair of alternating reads. Initially G=1550 by the [published exhaustive gap range](https://primegap-list-project.github.io/fully-analyzed/), forcing both starts below 1.862 billion even allowing the skipped gaps. The [computed maximal gap records](https://primerecords.dk/primegaps/maximal.htm) give G≤354 through 10^10; the exact sieve below then reduces the relevant cutoff to 740,772 and finds no three-agreement aliases there. Consequently all three observing gap ratios must be the same in any remaining alias. Ratio 1 would give the same start from the first observation, so it is excluded.

If the second block's sampled ordinary gaps are λ times the first block's, the sampled midpoints are the first midpoints divided by λ. This is an exact reduction. It is not another gap bound.

## Why the constant-ratio case deserves a separate test

The two integer blocks y+{0,4,6,10,12,24} and 2y+{3,5,15,17,33,39} always agree on eta gap positions 1,3,5: the first block's sampled gaps are twice the second's, and the second midpoints are twice the first's. These twelve linear forms are jointly admissible (test the primes 2,3,5,7,11; any larger prime has more residue classes than forms). To force consecutivity, for every intervening odd affine form choose its own prime >100 and force that form to be divisible by it. No required form vanishes there: the affine root fractions are distinct from those of all intervening forms, and their pairwise comparison numerators are nonzero of absolute value <100. CRT combines the prescriptions, which preserve admissibility of the twelve required forms. Thus the prime-tuples conjecture would give arbitrarily large five-probe collisions for consecutive blocks. This is conditional and does not prove a collision below 2⁶⁴.

```js
const N=Math.ceil(354**3/2)+5*354+10,m=new Uint8Array((N>>1)+1),P=[];
for(let x=3;x<=N;x+=2)if(!m[x>>1]){
 if(x*x<=N)for(let k=x*x;k<=N;k+=2*x)m[k>>1]=1;
 if(x>3)P.push(x);}
let T=Math.floor(354**3/2),trace=[];
while(true){let G=0;for(let i=0;i+5<P.length&&P[i]<=T;i++)
 for(let j=i;j<i+5;j++)G=Math.max(G,P[j+1]-P[j]);
 let next=Math.min(T,Math.floor(G**3/2));trace.push([T,G,next]);if(T===next)break;T=next;}
let map=new Map(),hits=[];
function gap(i){return (P[i+1]-P[i])*(P[i+1]+P[i])/24;}
for(let i=0;i+5<P.length&&P[i]<=T;i++){let k=[gap(i),gap(i+2),gap(i+4)].join();if(map.has(k))hits.push([P[map.get(k)],P[i]]);map.set(k,i);}
const W=[46567,23279].map(p=>{let i=P.indexOf(p);return {p:P.slice(i,i+5),g:Array.from({length:4},(_,j)=>gap(i+j))};});
console.log({N,T,trace,windows:map.size,hits,W});

if(map.size!==59585||hits.length||T!==740772||JSON.stringify(W.map(o=>o.g))!=="[[23285,62108,7765,38830],[23285,3882,7765,27188]]")throw Error("census or witness");
```
