# Five fixed integer seams are necessary and sufficient after the mod-four bank

The [mod-four reconstruction theorem](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md) resolves each remaining converse pair by one adaptively chosen exact seam read. If the exact seam addresses must instead be fixed in advance, the universal minimum is **five**, for every n≥5. At n=5 the six minimum banks are exactly the perfect matchings of the Petersen disjoint-duad graph.

**Proof.** Represent a cut by a binary vertex coloring modulo its global complement. On a seam consisting of two disjoint duads, the cut and its full converse give different exact counts iff both duads are monochromatic. When both are monochromatic, their count is 0 or 4; when at least one duad is split, it is 2. Each seam succeeds on exactly one quarter of the cut classes, since the two equalities are independent. Four seams cannot cover all classes: the four success sets share the all-equal class, so their union is strictly smaller than the sum of their sizes.

For the upper bound use any five labels (0,1,2,3,4) and the five seams
```
01|23, 02|14, 03|24, 04|13, 12|34.
```
They pair off all ten duads exactly once. A cut restricted to the five labels has smaller shore of size zero, one, or two. Size zero is immediate. At size one only four seams can be spoiled, because the four incident duads are each used exactly once. At size two the unique seam containing that shore as a duad succeeds. This also works inside a larger board because seam counts depend only on the four involved labels. Conversely at n=5 a cut with smaller shore a chosen duad is caught only by a seam containing that duad: the other shore has only three vertices, so two monochromatic duads cannot both fit there. Every duad must occur somewhere; at five seams it occurs exactly once. Those are precisely perfect matchings, and the replay counts six. This gives an exact 1 versus 5 adaptive/nonadaptive separation when all mod-four reports are supplied as a first stage, not a bound on the total size of an optimal mixed-precision query bank.

**Gilbreath connection.** The [zero-middle screen](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) has the same quantifier distinction: a branch can tell us which high digit to keep, whereas a static read list must cover all relevant branches before seeing any. This is an exact finite tournament instance of the distinction, not an assertion that the Gilbreath static overhead is five.

~~~js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!E[i].some(v=>E[j].includes(v)))S.push([E[i],E[j]]);
const cover=S.map(s=>Array.from({length:16},(_,v)=>s.every(([i,j])=>((v>>i)^(v>>j))%2===0)?1<<v:0).reduce((a,b)=>a|b,0));
let count=0, samples=[];
for(let m=1;m<1<<15;m++){let b=0,c=0;for(let j=0;j<15;j++)if(m>>j&1){b|=cover[j];c++;}if(c===5&&b===65535){count++;samples.push(m);}}
if(count!==6)throw Error(count);
console.log({count, first:S.filter((_,i)=>samples[0]>>i&1)});
~~~
