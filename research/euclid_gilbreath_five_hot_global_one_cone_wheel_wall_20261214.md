# A five-prime wheel isolates a depth-37 hot cone in the entire strip

**Main result.** Consider a normalized gap strip g_i≤6 with at most five hot digits (g_i≥4) in every 38-gap window. If its offsets pass the prime tests through 37, its depth-37 row has **at most one** nonbinary cell, not just disjoint nonbinary cones. The same conclusion holds for an actual consecutive-prime strip above 37 subject to these bounds; the gap bounds are not proved for actual primes.

Input: [Hadamard's six sharp depth-37 words](https://github.com/eliottcassidy2000/math/commit/451bb170b6f4224664d5c9f354652625b47deaf1) (cap 6, five hot, apex 2), and [the disjoint-join observation for the different two-hot words](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c). The new packing step uses gaps in the wheel itself and excludes a second occurrence even when the two words are arbitrarily far apart.

## Five wheel primes, two allowed heads, two distinct components

For packing the six named words it suffices to use just P={3,5,7,11,13}, W=15015. Write the half-offsets as successive increments g+1. If the whole strip omits one residue at each prime in P, choose one omitted class per prime and translate simultaneously by CRT so that 0 is omitted at all five. Thus every half-offset becomes a wheel unit, and successive steps have length at most 7. This argument does not require that the omitted classes be unique or that the strip be periodic.

Test the cumulative half-offsets of each of the six motifs against each of the W possible translated start residues. The only allowed heads are 58 for the three forward words and 14849 for the three reverse words. All six span 108 units. The two starts belong to disjoint components of the walk with steps at most 7: the corresponding unit components are [16,829] and [14186,14999]. Their bounding consecutive-unit gaps are [8,16], [829,838], [14177,14186], [14999,15007], using lifts in one period. A step of length at most 7 cannot cross any of these gaps. Each component that can contain a motif therefore contains just one possible lifted start, and the other components have none. A fixed start can realize only one word. The claim follows by classifying each 38-gap cone locally, without assuming a global hot quota. With a nonbinary cell the entire strip spans at most 813 half-offset units (1626 in physical prime coordinates).

The five primes are inclusion-minimal **for this packing claim about the six named motifs without a sliding hot quota**. Deleting 3,5,7,11,13 respectively gives largest consecutive-unit jump 5,6,7,7,7. Each reduced wheel admits its full increasing unit walk with increments ≤7. Take a forward word at the lift 58; repeat its allowed unit start by a full reduced period and place the same word there, joining them by the full unit walk between the end of the first motif and the next start. This meets the reduced wheel and shows no bound of one motif there. It is not an actual-prime construction, and the bridge need not keep the local five-hot quota.

## First bridge across the cap-six wall

Increase the normalized raw cap to 7, i.e. allow steps of length 8, but keep the motifs themselves unchanged. There is now a first possible successive pair: a reverse motif at 14849 ends at 14957, and the next forward head is 15073. The unit walk between those points has 39 gaps of maximum size 8 and can join any reverse word to any forward word. The other directed gap, from a forward motif ending at 166 to the reverse head 14849, still has a wheel gap of size 11, so no cap-seven walk can cross it. Skipping extra periods is also impossible because it would cross that same gap.

The short bridge has eight hot steps, and the first 38 bridge steps have seven. In **any** cap-seven bridge there are seven distinct hot steps charged to these seven consecutive-unit gaps of size at least 5: one step of length ≤8 cannot cover two such gaps. To cover the first 38 unit gaps, the bridge needs at most 38 of its own steps starting at 14957; if it skips the last boundary of that prefix it uses no more steps. Consequently two motifs still cannot coexist if every 38-gap window has at most six hot entries. Seven is the exact sliding hot quota for this packing test on the fixed wheel at raw cap seven: the full unit bridge, together with any chosen forward/reverse pair as above, has at most seven hot entries per 38-gap window. This does not classify all depth-37 nonbinary cones at the larger digit cap.

## Exact replay

```js
const motif=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010"];
const P=[3,5,7,11,13],M=15015,good=(x,p=P)=>p.every(q=>x%q!==0);
const offsets=w=>{let a=[0];for(const g of w)a.push(a.at(-1)+1+Number(g));return a;};
const O=motif.map(offsets),heads=[];
for(let x=0;x<M;x++)for(let i=0;i<6;i++)if(O[i].every(y=>good(x+y)))heads.push([x,i]);
if(JSON.stringify(heads)!=="[[58,0],[58,1],[58,2],[14849,3],[14849,4],[14849,5]]")throw Error("heads");
const U=(l,r,p=P)=>Array.from({length:r-l+1},(_,i)=>l+i).filter(x=>good(x,p));
const steps=u=>u.slice(1).map((x,i)=>x-u[i]);
for(const [a,b] of [[8,16],[829,838],[14177,14186],[14999,15007]]){
 if(String(U(a,b))!==[a,b].join(",")||b-a<=7)throw Error("wall");
}
if(Math.max(...steps(U(16,829)),...steps(U(14186,14999)))!==7)throw Error("components");
if(O.some(o=>o.at(-1)!==108))throw Error("span");
const want=[5,6,7,7,7];
for(let i=0;i<P.length;i++){
 const Q=P.filter((_,j)=>i!==j),m=Q.reduce((a,b)=>a*b,1);
 if(Math.max(...steps(U(1,m+1,Q)))!==want[i])throw Error("prime removal");
}
const bridge=steps(U(14957,15073));
if(Math.max(...steps(U(166,14849)))!==11||bridge.length!==39||Math.max(...bridge)!==8
   ||bridge.slice(0,38).filter(x=>x>=5).length!==7)throw Error("bridge");
for(let i=3;i<6;i++)for(let j=0;j<3;j++){
 const w=[...motif[i]].map(Number).concat(bridge.map(x=>x-1),[...motif[j]].map(Number));
 const max=Math.max(...w.slice(37).map((_,k)=>w.slice(k,k+38).filter(x=>x>=4).length));
 if(max!==7)throw Error("hot window");
}
```
