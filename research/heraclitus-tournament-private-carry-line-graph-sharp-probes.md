# Marked private-carry probes recover a tournament up to converse

[Hardy's directed private-carry observer](https://github.com/eliottcassidy2000/math/blob/7d9c14e564563b135ea7870cd50ef3fe6ef765ef/research/hardy-gilbreath-private-bit-graph-and-tournament-closure.md) counts named final segments at the fair setting. [Fermat's common-bias refinement](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6) shows that common biases still see only the score multiset, and shared-private joint reads can distinguish some ties. The marked two-edge experiment below recovers the whole orientation modulo global converse, and gives an exact fault budget. It is distinct from [the minimum bank preserving only named final segments](https://github.com/eliottcassidy2000/math/blob/7a3fa3b03b9db04c59264c7c14d5c7f0982ae603/research/erdos-tournament-private-carry-minimum-banks-chan-pak.md).

## The exact two-edge read

A directed edge e=u→v activates when I_e=X_u(1−X_v)=1, where the X are shared fair independent vertex bits. Select which two private bits are fair; set every other private bit to zero. The signed carry bias is
    B_ef = E[(1−I_e)(1−I_f)] = 1/2 + E[I_e I_f].
For two edges meeting at a named vertex, E[I_e I_f]=1/8 if they both enter or both leave it, and zero for a directed path of length two. The two exact answers 5/8 and 1/2 encode one orientation-comparison bit. Disjoint edges give the constant 9/16, and one fair edge gives the constant 3/4. Global converse preserves all these tests, since complementing every X swaps the two events simultaneously.

## Sharp calibration cost and faults

Fix a reference orientation for every unordered edge. The unknown orientation bits live on the vertices of the line graph L(K_n). Every useful read compares the bits of two adjacent vertices of this line graph, with a known offset determined by the reference arrows. Thus readings determine the bits modulo global complement exactly when their probe graph is connected: XOR along a spanning tree decodes, and flipping one disconnected component leaves all available answers unchanged. For m=binom(n,2), a tree of **m−1** distinct comparisons is necessary and sufficient. An arbitrary connected simple carrier works the same way; with c edge-containing components the exact cost is m−c and there are c independent converse choices. A single known direction in each component, or a named one-edge read with known unequal vertex marginals at its endpoints, resolves each remaining choice.

More generally, a nonrepeated probe graph with edge connectivity λ distinguishes every orientation up to converse under t arbitrary wrong answers and e erased answers iff 2t+e<λ. The difference of two transcripts is the edge boundary of the set of flipped reference bits. Thus the minimum Hamming distance equals the minimum cut, and disjoint radius-t decoding after e erasures gives both directions of the bound.

For the full bank of adjacent-edge pairs on K_n, λ=2n−4 for n≥3. A singleton line-graph vertex has degree 2n−4. Conversely, color an arbitrary nontrivial split of K_n's edges red and blue. At least two vertices of K_n meet both colors: two pure vertices of opposite colors cannot share an edge, so if only one mixed vertex existed, all edges from it would have the common pure color. At every mixed vertex, the number of crossing pairs is a·(n−1−a)≥n−2. Summing proves the matching lower bound. Hence the full bank corrects **n−3 wrong readings** (or any combination with 2t+e≤2n−5). At n=4 five exact probes suffice, or the 12-probe bank corrects one wrong reading; at n=5 nine exact probes suffice, or the full bank corrects two.

## Correlated but calibrated inputs

The same interaction survives [Weil's stationary Markov setting](https://github.com/eliottcassidy2000/math/blob/884cd561ee0c6cf87e3690ee122d0b09b8730edf/research/weil-gilbreath-markov-carry-overlap-and-seam-correction.md): any joint law with fair marginals and full support has orientation-blind singleton means, since P(X_u=1,X_v=0)=P(X_u=0,X_v=1). The calibrated quantity B_ef−B_e−B_f+1 equals E[I_e I_f]. It vanishes for a path and is positive for a fork, including any fair binary Markov chain whose two transition probabilities are positive. In a complement-invariant law the remaining global converse ambiguity is exact. Without a quantitative lower bound on the triple-event probability this is an exact arithmetic decoder, not a uniform finite-sample guarantee from noisy empirical estimates.

This is a linear structural transfer for named tournament tilings; no prime-gap law is assumed. The full labeled tournament up to converse determines the number of Hamiltonian paths (reversing each path preserves the count), but its recovery does not establish the Chan–Pak conjecture.

~~~js
for(const n of [4,5]){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const m=E.length, pair=[];
 for(let e=0;e<m;e++)for(let f=e+1;f<m;f++)if(E[e].some(v=>E[f].includes(v)))pair.push([e,f]);
 const tree=[], got=new Set([0]);
 while(got.size<m){const [e,f]=pair.find(([e,f])=>got.has(e)!==got.has(f));tree.push([e,f]);got.add(e);got.add(f);}
 const minDist=Math.min(...Array.from({length:(1<<(m-1))-1},(_,i)=>i+1).map(z=>pair.filter(([e,f])=>((z>>e)^(z>>f))&1).length));
 if(minDist!==2*n-4||tree.length!==m-1)throw Error("distance or tree");
 let seen=new Set();
 for(let t=0;t<1<<(m-1);t++){
  const orient=E.map(([i,j],e)=>((t>>e)&1)?[j,i]:[i,j]);
  let bits="";
  for(const [e,f] of tree){
   const [[u,v],[a,b]]=[orient[e],orient[f]];
   let total=0;
   for(let X=0;X<1<<n;X++)for(let Y=0;Y<4;Y++){
    const g=(X>>u&1)*(1-(X>>v&1))*(Y&1);
    const h=(X>>a&1)*(1-(X>>b&1))*(Y>>1);
    total+=(g^h)?-1:1;
   }
   const expected=(u===a||v===b)?5:4;
   if(8*total!==expected*(1<<(n+2)))throw Error("probe");
   bits+=expected===5?"1":"0";
  }
  if(seen.has(bits))throw Error("collision");seen.add(bits);
 }
 if(seen.size!==1<<(m-1))throw Error("missing orientations");
 console.log({n,tests:tree.length,orientations:seen.size,minDist});
}
~~~
