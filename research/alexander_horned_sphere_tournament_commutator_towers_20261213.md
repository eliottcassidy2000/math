# Alexander’s horned sphere and an ordered-path tournament spectrum

Alexander’s [1924 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) builds the sphere by attaching pairs of shrinking hooked pieces to each of the previous pieces. The [original construction and exterior loop](https://web.math.ku.dk/~moller/f03/algtop/notes/alexander.pdf#page=3) show why the order of hooking, and not just the number of pieces, matters. The embedded surface is intrinsically S², but its exterior has nontrivial fundamental group. By [Alexander duality, Hatcher Corollary 3.45](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf#page=71), the complement has the same reduced integral homology as the complement of a standard sphere: two components, with zero positive-degree homology. In particular the nontrivial exterior group has zero abelianization.

There are two distinct comparison levels.

1. **Actual embeddings, exact blind spot.** Fix any triangulated abstract sphere K and any tournament on its vertices. Transport K by a parametrization to the round sphere or to Alexander’s sphere. The edge orientation table, each marked facial triple, every induced subtournament and every matrix derived from that orientation table are identical, while the exterior groups differ. The wild image of a simplex here is a topological simplex, not necessarily PL. This extends the distinction in the [March tournament-hypercube topology](https://github.com/eliottcassidy2000/math/blob/93bc4e28126504e70c6f9ca4f5d069708016446b/04-computation/baer_topology_89b.py) and [transitive-class permutohedron](https://github.com/eliottcassidy2000/math/blob/47f9435010ef44e921bd735bd9066e08deedac49/04-computation/translucent_extended_s271.py): their combinatorial or intrinsic geometry is not an invariant of how a surface is embedded in three-space. Likewise, a [surface cyclic-face obstruction in first homology](https://github.com/eliottcassidy2000/math/commit/709392a46a623d0369a15c8c28837dca25294ebe) can read a marked surface but not the nonabelian groups of its embedding complement.
2. **Tournament towers, exact test of what to retain.** At level n form the ordered sum of 2^n directed three-cycles, indexed by binary words w of length n. All inter-block arrows point forward. Put a base path from a common basepoint to each block (a retained tree, external to the tournament orientation). Its loop x_w follows its directed three-cycle. The based graph is a bouquet of 2^n circles up to collapse of this tree. Paths may traverse edges backwards; these are based topological walks, not directed reachability.

## Same stage tournaments, different limit groups

Mark each parent loop with one of the following words in its two child loops a=x_{w0}, b=x_{w1}:
```
hooked:  a b a⁻¹ b⁻¹
flat:    a a⁻¹ b b⁻¹ .
```
The marks are continuous based graph maps after subdividing paths. Neither is claimed to be the bonding map of Alexander's actual complement. One can use mapping telescopes to realize the direct-limit fundamental groups (a compact loop and a compact homotopy lie in a finite initial telescope, which retracts onto its final level).

The two models have the same tournaments at every stage, and each transition uses every child once in each direction, with the same raw length and zero signed total. After k transitions every particular descendant has 2^k traversals, half of each sign, in each unreduced path. This follows by induction; a letter of either sign expands into both signs of both children. Thus even the signed **per-descendant** tally at every finite depth agrees.

Yet the hooked maps are injective on fundamental groups. The target free group is the free product over parents of its two-generator factors; within its own factor each nontrivial commutator has infinite order, and a reduced alternating word in nonzero powers stays reduced as a free-product word. The root loop consequently survives every level, with freely reduced length 4^k, since the two child alphabets at each commutator are disjoint. The hooked limit is a nontrivial perfect group: every earlier generator becomes a commutator at the next level, so its abelianization is zero. In particular every homomorphism from it into a solvable group is trivial. The flat maps kill every generator immediately and their direct-limit group is trivial.

This gives a precise extra coordinate for a topology-aware tournament spectrum: store **ordered based words and their bonding maps** alongside intrinsic orientation data. Identity/nonidentity of the transported loop distinguishes the two systems when every intrinsic orientation, signed-usage and homology read agrees. Changing the chosen generators changes the word presentation, not whether the loop survives. This models the complement's zero-homology/nontrivial-loop distinction, not its exact group or wild locus.

## Position on the transitive–intransitive spectrum

With r=2^n triangle blocks and N=3r vertices, there are exactly r cyclic triples. Every other triple is transitive since two blocks joined in one direction cannot make a cycle. Exactly r arc reversals are necessary and sufficient to make the entire stage transitive: each disjoint triangle requires one, and flipping one per block suffices. Thus the two marked limits remain separated even though the proportion of cyclic triples and the normalized edit distance to transitive both tend to zero.

The same separation can be placed at any limiting cyclic-triple density in [0,1/4]. Add an identical final filler block consisting of a regular tournament of odd size k, and retain no new read loops there. Its directed-triangle count is k(k²−1)/24, by subtracting the sum of binom(outdegree,2) from binom(k,3); all mixed triples are transitive. For a desired density δ strictly between 0 and 1/4, choose k such that k/(k+3r) tends to (4δ)^(1/3). At δ=0 omit the filler; at δ=1/4 take k/r→∞. The spectral comparison is stagewise exact; no nested embedding of the filler is assumed. This shows the extra coordinate is not a proxy for closeness to transitivity at either end.

## Exact finite controls

The replay checks 28 stage/filler triangle counts and verifies, through substitution depth 7, equality of the signed descendant multisets with opposite free reductions.

```js
const choose3=n=>n*(n-1)*(n-2)/6;
function count(m,k){
 const n=3*m+k;const win=(x,y)=>{if(x<3*m&&y<3*m){const a=Math.floor(x/3),b=Math.floor(y/3);return a===b?(y-x+3)%3===1:a<b;}
 if(x<3*m||y<3*m)return x<3*m;
 return (y-x+k)%k<=((k-1)/2);}
 let C=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)if(win(a,b)===win(b,c)&&win(b,c)===win(c,a))C++;
 return C;
}
const inv=W=>W.slice().reverse().map(i=>-i);
const red=W=>{const s=[];for(const z of W)if(s.length&&s.at(-1)===-z)s.pop();else s.push(z);return s};
function iterate(k,good){
 let W=[1];
 for(let i=0;i<k;i++)W=W.flatMap(j=>{const x=2*Math.abs(j)-1,y=x+1,u=good?[x,y,-x,-y]:[x,-x,y,-y];return j>0?u:inv(u)});
 return W;
}
let tournaments=0,depths=0;
for(const m of [1,2,4,8])for(const k of [0,1,3,5,7,11,17]){
 if(count(m,k)!==m+(k===0?0:k*(k*k-1)/24))throw Error([m,k]);
 tournaments++;
}
for(let k=1;k<=7;k++){
 const x=iterate(k,true),y=iterate(k,false),a=x.slice().sort((a,b)=>a-b).join(),b=y.slice().sort((a,b)=>a-b).join();
 if(a!==b||x.length!==4**k||red(x).length!==4**k||red(y).length!==0)throw Error(k);depths++;
}
console.log({tournaments,depths});
```
