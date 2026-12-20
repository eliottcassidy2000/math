# Field-dependent triangle-readout anchor minima through 257

Relax [the fixed seven-anchor obstruction](https://github.com/eliottcassidy2000/math/blob/c94a257833ad102d6a01036cb584243541d836c4/research/hadamard-elliptic-seven-uniform-anchors-sharp.md) by allowing the board to depend on the prime field size, still using identical wiring for every nonsingular cubic at each fixed size. The precise minima are four at 35 primes and five at 18 primes, among the 53 primes 5 through 257. In particular none of the fixed-recipe obstruction fields individually needs six or seven. This is a finite experiment with exhaustive certificates, not a uniform upper bound.

Replay the linked verifier with the prime list from the witness rows below; use the same signatures and actual nonsingular cubic menus. Start with a null array best of length qs.length outside the anchor-size loop. Replace the code starting with let i=0 inside the signature loop by:

```js
for (let i=0;i<qs.length;i++) {
  if (best[i]) continue;
  const s=new Set;
  for (const [k,l,r] of menus[i])
    s.add(v[0]*k*l+v[1]*k*r+v[2]*l*r+2*(v[3]*k+v[4]*l+v[5]*r));
  if (s.size===menus[i].length) best[i]=[n,ind,P,M,Z];
}
```

Remove its old summaries/assertion and emit best after the complete size loop. Equal positive/negative masks are impossible because each menu has a nonzero trace and its twist; unequal masks can be ordered by twisting. An additive baseline cannot affect injectivity. At each size all distinct signatures are exhausted for each field still lacking a witness; hence the first success is minimal. Each row gives q, minimum n, sorted anchor indegrees, and the positive, negative, zero masks. Any anchor tournament realizing the listed indegrees works.

```json
[[5,4,[0,1,2,3],0,13,2],[7,5,[0,1,2,3,4],0,8,19],[11,5,[0,1,2,3,4],0,8,19],[13,5,[0,1,2,3,4],0,13,18],[17,4,[0,1,2,3],2,9,6],[19,4,[0,1,2,3],1,12,3],[23,5,[0,1,2,3,4],0,11,20],[29,4,[0,1,2,3],0,11,14],[31,4,[0,1,2,3],0,11,13],[37,5,[0,1,2,3,4],0,11,20],[41,5,[0,1,2,3,4],0,11,20],[43,5,[0,1,2,3,4],0,11,20],[47,5,[0,1,2,3,4],0,11,29],[53,4,[0,1,2,3],2,9,6],[59,4,[0,1,2,3],0,13,15],[61,4,[0,1,2,3],0,11,4],[67,4,[0,1,2,3],0,11,15],[71,5,[0,1,2,3,4],0,11,30],[73,5,[0,1,2,3,4],0,11,31],[79,5,[0,1,2,3,4],0,11,16],[83,5,[0,1,2,3,4],0,11,29],[89,5,[0,1,2,3,4],0,13,19],[97,4,[0,1,2,3],1,12,6],[101,5,[0,1,2,3,4],0,11,26],[103,4,[0,1,2,3],1,6,9],[107,4,[0,1,2,3],0,11,13],[109,4,[0,1,2,3],1,6,11],[113,4,[0,1,2,3],1,12,15],[127,4,[0,1,2,3],0,13,2],[131,4,[0,1,2,3],0,13,10],[137,4,[0,1,2,3],0,11,7],[139,4,[0,1,2,3],0,11,14],[149,4,[0,1,2,3],0,13,3],[151,4,[0,1,2,3],0,13,15],[157,4,[0,1,2,3],0,11,13],[163,4,[0,1,2,3],0,11,4],[167,4,[0,1,2,3],2,9,13],[173,5,[0,1,2,3,4],0,11,25],[179,4,[0,1,2,3],1,6,11],[181,4,[0,1,2,3],0,11,7],[191,4,[0,1,2,3],0,11,4],[193,4,[0,1,2,3],0,11,13],[197,4,[0,1,2,3],0,11,7],[199,4,[0,1,2,3],0,11,4],[211,4,[0,1,2,3],0,11,4],[223,4,[0,1,2,3],0,13,15],[227,4,[0,1,2,3],1,12,3],[229,4,[0,1,2,3],0,11,15],[233,5,[0,1,2,3,4],0,11,20],[239,5,[0,1,2,3,4],0,11,20],[241,5,[0,1,2,3,4],0,11,30],[251,4,[0,1,2,3],0,11,4],[257,4,[0,1,2,3],0,11,7]]
```

This separates the quantifiers sharply on this finite range: there is no common six-anchor recipe, but each field separately admits at most five. No assertion about global rank or curves outside this experiment.
