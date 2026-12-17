# Sharp linear repair of the three-band Pascal dictionary

For the [full three-band dictionary](https://github.com/eliottcassidy2000/math/blob/de05fc5f4d6c6455267601fd556f1a29828240b4/research/gilbreath-three-band-coordinate-deletion-sharp-graphic-repair.md) on N≥4 coordinates, the minimum kernel dimension of an **arbitrary binary linear quotient with graphic image** is

    floor((N−1)/3).

Thus allowing arbitrary linear kernels can save exactly one coordinate compared to deletion when 3 divides N, and none otherwise. Moreover when 3 divides N the optimal kernel is unique: it identifies precisely the adjacent pairs at positions (3,4),(6,7),…,(N−3,N−2). Positions are numbered from one. This concerns all named subset ranks of the *projected* dictionary, not preservation of every original rank by the quotient alone.

The full dictionary consists of singletons e_i, pairs e_i+e_j at distances 1 or 2, and sums of four consecutive coordinates. Let v_i be the image of e_i under the quotient map. Loops and parallel elements are allowed in the graphic image.

## Lower bound: charge the first appearance of a direction

Call i fresh when v_i is outside the span of its predecessors. Suppose i,i+1,i+2 are all fresh, with i≥2. Their images are linearly independent. The preceding v_(i−1) is either zero, or independent of all three together: a relation involving any fresh element would contradict freshness at the largest index in the relation.

* If the preceding image is zero, the named quartet gives v_i+v_(i+1)+v_(i+2). The three singletons and their three named pairs complete a Fano restriction.
* If it is nonzero, the four images are independent. Contract the named singleton v_(i−1), so the same quartet and the same six named elements give a Fano minor.

Both contradict graphicness (simple rank-three graphic matroids have at most six elements). Therefore every consecutive triple starting at or after position two contains a nonfresh element. Partition positions 2,…,N into consecutive disjoint triples plus a remainder: there are at least floor((N−1)/3) nonfresh positions. The singleton images span the quotient, so the number of nonfresh positions equals the kernel dimension. No inference about independence of discarded coordinates is needed.

## Matching construction: identify rather than delete

Choose basis vectors w_h in a quotient of dimension N−floor((N−1)/3). Put

    v_i = w_(i−floor((i−1)/3)).

This produces the label string A,B,C,C,D,E,E,F,G,G,… . Every length-four interval repeats a label, so the quartet XOR has weight zero or two in the w-basis. Singleton and pair images already have weight at most two. Every vector of weight at most two is a binary incidence column with a root row omitted: one bit joins that vertex to the root, two bits join the named vertices, zero is a loop. This single incidence representation preserves all named subset ranks. The kernel identifies neighboring copies rather than killing either one.

## Rigidity at N divisible by three

Write N=3q. If equality holds, positions 2,…,N have exactly q−1 nonfresh positions, and their q intervening strings of fresh positions each have length at most two. Since 2q positions in that suffix are fresh, every string has length exactly two. Thus position 1 is fresh and the nonfresh positions are j=4,7,…,N−2.

For any such j, the previous v_(j−1) is nonzero and the next two positions are fresh. If v_j and v_(j−1) were independent, these and the next two images would be four independent images in a consecutive quartet. Contract its first singleton to obtain the same forbidden Fano minor. Hence v_j is either zero or v_(j−1). For j=4, its preceding three positions are independent, ruling out zero by the preceding-three version of the Fano restriction. For later j, induction gives a nonzero image at j−3 and the next two positions after that are fresh; the preceding triple is again independent and rules out zero. Therefore all optimal quotients identify the stated pairs. Their independent differences generate the entire kernel.

The interval condition is the reason the disjoint four-coordinate lower bound was not sharp: the relevant resource is the earliest appearance of an independent direction, which couples overlapping Fano tests. The surviving graph plus the kernel register can describe the full abstract dictionary, but the proof does not identify which phase rows are supplied by actual primes.

## Replay

Checks the incidence construction, the Fano contraction, and the extremal freshness pattern. The rigidity of the kernel follows from the proof, not from enumeration of maps.

```js
console.log((()=>{
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let N=4;N<=24;N++){
 const v=Array.from({length:N},(_,i)=>1<<(i-Math.floor(i/3)));
 if(new Set(v).size!==N-Math.floor((N-1)/3))throw Error("rank");
 for(let i=0;i<N;i++){
  for(let j=i+1;j<=i+2&&j<N;j++)if(pop(v[i]^v[j])>2)throw Error("pair");
  if(i+3<N&&pop(v[i]^v[i+1]^v[i+2]^v[i+3])>2)throw Error("quartet");
 }
 let V=new Set(),D=[1,2,4,8,3,5,6,15];
 for(const v of D){const x=v&8?v^8:v;if(x)V.add(x)}
 if(V.size!==7||[...V].some(x=>x<1||x>7))throw Error("Fano");
}
for(let N=4;N<=19;N++){
 let M=-1,patterns=[];
 for(let b=0;b<(1<<N);b++){
  if(((b&(b>>1)&(b>>2))&~1)!==0)continue;
  const q=pop(b);
  if(q>M){M=q;patterns=[]}
  if(q===M)patterns.push(b);
 }
 if(M!==N-Math.floor((N-1)/3))throw Error("freshness bound");
 if(N%3===0&&patterns.length!==1)throw Error("freshness rigidity");
}
return "coordinate ranks and rigidity checked through N=19; graphic fixtures through N=24";
})())
```
