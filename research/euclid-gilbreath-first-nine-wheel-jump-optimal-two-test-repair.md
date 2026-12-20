# The first inherited nine-wheel jump: exact repair at its cut

Use the original nine-prime panel {3,5,13,43,47,67,761,1223,1409} and the standard coarse bands. At prefix **733699** (actual endpoint 11115869), the actual first binary row is **135** but the panel's first forced binary row is **138**. The endpoint is not supplied. This is also the first increase above 134 in the [million-gap final-wheel streamer](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md), starting its induction at 524288. It is not on that account claimed the first increase among all earlier independently cut wheels: those can retain dead-end paths.

Exactly **two** tests must be added to recover the sharp row 135 at this cut. All four minimum augmentations take one test from each of
```
{17,653761}, {193,57587}.
```
In particular the original ceiling 1409 can be kept by adding 17 and 193.

## Lower bound and literal local witnesses

At raw gaps (733585,733586) or (733596,733597), zero-based, add 2 to the first and subtract 2 from the second, within their given bands. Each is its own complete tape, and only the intermediate candidate is changed. These moved positions are 11113937=17·653761 and 11114291=193·57587. Both survive the original panel. At the rightmost cells of rows 134–138, the true sequence is (2,1,0,0,1), versus (4,3,2,2,1) for each alternative. Thus 135 cannot be passed with fewer than two tests, and 137 also fails without repair. The two isolated rejection lists are disjoint and exhaust the divisors for their respective bad tapes.

## Sufficiency

Run Shannon's symbolic streamer with N=733699, baseN=524288 and base row 134. It makes 28,061,078 pair requests, changes the deadline only on the final append, and gives row 138 on all paths. Thus all cells inherited from the previous prefix *in this cut's path set* are already binary at row 134. Further divisibility tests cannot undo that. Only the new rightmost cell of row 135 needs to be checked. Run the same wheel graph, pruning, singleton splits and diagram fold with each augmentation above. For the five successive right-ending cells, every one of the four runs gives the same value sets
```
{0,2}, {1}, {0}, {0}, {1}.
```
The nonempty true row-134 obstruction makes 135 sharp. No future bands beyond 733699 are used for this repair.

For reproducibility, retain the published streamer through the definitions of source and apply, replacing the rest of streamWheel beginning at its declaration of prev with:
```js
const Z=Uint32Array.from({length:139},(_,i)=>source(N-139+i)),ids=[];
for(let d=0;d<=138;d++){
 if(d>=134)ids.push(Z[138-d]);
 for(let i=0;i<138-d;i++)Z[i]=apply(Z[i],Z[i+1]);
}
function values(x){
 if(x<256)return [x];
 return [...new Set(nodes[x][1].flatMap(values))].sort((a,b)=>a-b);
}
return ids.map(values);
```
Call this version on each indicated augmented panel at N=733699. For the unaugmented inherited-row check, use the unmodified streamer at N=733699 instead. The exact repair is local to this finite cut, not a uniform growth estimate or a proof of prime adjacency.
