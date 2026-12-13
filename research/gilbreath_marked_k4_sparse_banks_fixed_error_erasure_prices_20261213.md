# The exact price of noisy marked-K4 comparisons on sparse wall banks

Use [Gauss's one-hot submask bank](https://github.com/eliottcassidy2000/math/commit/58d93ece8585bdb4a5d6a7bd3895dc2a166d0728), [Euler's noiseless sparse-component test](https://github.com/eliottcassidy2000/abstract-structures/commit/7da7f35b8d195742323272c86d77a67745dbe7a4), and [the archived marked four-vertex cut chart](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md). The two slot bits are the two anchor edges; the middle edge reads their XOR. Each chosen read uses the same named input positions and is one graph edge. Parallel edges mean fresh repetitions, not extra arcs on one tournament. Ground is a named slot whose value is known zero.

Let the bank have N unknown slots, the mark word have weight at most k≥1, and the transcript contain at most e erroneous and s erased replies. We optimize **fixed** marked comparisons. Set D=2e+s+1. For detection distinguish zero from nonzero; for localization recover the entire sparse slot word. Put q=min(k,N) for detection and q=min(2k,N) for localization. Then the exact numbers of reads are
```
D=1:             N − floor(N/(q+1)).
D≥2 and q<N:    ceil(N D/2).
D≥2 and q=N:    ceil((N+1) D/2).
```
Thus at eight slots and at most one contact, one allowed lie makes the exact fixed cost **12 both to detect and to locate**. This extends to at most three contacts when localizing eight slots. At four possible contacts the full complement obstruction raises fixed localization to 14. These are prices of slot observations, not a sparsity statement about prime arrays.

## The one cut condition

Two noiseless transcripts differ precisely on comparisons crossing the symmetric difference S of their input supports. To distinguish them despite e lies and s erasures, there must be at least D comparisons in that cut: if not, erase up to s of the disagreements and split the remaining at most 2e between the two candidates to make one transcript. Conversely a cut of size D cannot be hidden. For localization every nonempty S of size ≤min(2k,N) is a difference of two legal words by splitting S in two. For detection compare every nonempty input support with zero. Thus exactly the cuts on unknown subsets of size 1 through q must have at least D edges.

For D=1 this says any ungrounded component has at least q+1 vertices. A tree in each component attains the stated bound; if q=N, connect all slots to ground. For D≥2, singleton cuts force degree≥D on every unknown; if q=N then the cut of all unknowns forces degree≥D also at ground. These are the respective edge-count lower bounds by handshaking.

## Matching constructions use cycles and one chord layer

Use n=N vertices if q<N (ignore ground), or n=N+1 if q=N (use one vertex as ground). It suffices to build a loopless D-edge-connected multigraph on n vertices with ceil(nD/2) edges. At n=2 use D parallel edges.

If D is even, use D/2 copies of a cycle on n vertices. If D is odd and at least three, use (D−1)/2 copies of the cycle and add a chord layer. For even n this is the antipodal perfect matching. For odd n=2h+1≥5, index vertices cyclically from 0, pair i with i+h for 0≤i<h, and add one edge from 2h to 1. At n=3 use the two edges from vertex 0 to the others.

A cut meeting the simple cycle at least four times already has size ≥2(D−1)≥D. A cut meeting it twice has a smaller shore which is one cyclic interval of size at most floor(n/2). In the even construction its antipodal chord crosses. In the odd n≥5 construction any vertex in that interval other than 2h has a matching chord of cyclic distance h; the interval cannot contain both ends. If the interval is just {2h}, the extra edge crosses. The n=3 case follows by singleton cuts. Thus each twice-cut gains at least one extra edge. This proves exact optimality for every admissible sparsity and noise budget, including the point where grounding becomes unavoidable.

The argument also lower-bounds fixed reads taken at **arbitrary wall locations** for Gauss's original one-launch detection/slot-localization question: on its disjoint-support witness launches every location is either a single named slot or ground, so such a read induces at most one of these edges. The larger-k theorem concerns sparse *bank words*. It does not assume multiple actual launches always occupy distinct slots: physical collisions can cancel before any bank read.

## An adaptive contrast for one-hot banks, only erasures

With no wrong replies and one optional contact, adaptive **localization** needs floor(N/2)+1 comparisons for N≥1, rather than ceil(2N/3) in general. Along the truthful zero branch a query tests at most two as-yet-possible singletons. If it tests two and returns one, one further anchor comparison distinguishes the pair. If one candidate remains, test it directly. The lower bound is the same counting: to achieve N/2 reads at even N every step on the zero branch would have to test two new candidates, and the last positive response would leave two indistinguishable candidates at the deadline. For odd N the zero branch already needs ceil(N/2). With s erasures but no wrong replies, repeat erased comparisons until read; this adds exactly s in the worst case. An adversary can erase the first s comparisons, leaving an ordinary noiseless adaptive problem with unchanged possible inputs. Detection similarly takes ceil(N/2)+s. For example one erasure at N=8 costs six adaptive localization reads but eight fixed ones. No optimal adaptive claim with actual lies is made here.

## Replay

The construction was checked exhaustively on 163,560 cuts, for 2≤n≤13 and 2≤D≤11.

```js
function bank(n,D){
 if(n<2)throw Error('vertex count');
 if(n===2)return Array.from({length:D},()=>[0,1]);
 const E=[];
 const cycle=()=>{for(let i=0;i<n;i++)E.push([i,(i+1)%n]);};
 if(!(D&1)){for(let j=0;j<D/2;j++)cycle();return E;}
 for(let j=0;j<(D-1)/2;j++)cycle();
 const h=n>>1;
 if(n%2===0){for(let i=0;i<h;i++)E.push([i,i+h]);}
 else if(n===3)E.push([0,1],[0,2]);
 else {for(let i=0;i<h;i++)E.push([i,i+h]);E.push([n-1,1]);}
 return E;
}
let cuts=0;
for(let n=2;n<=13;n++)for(let D=2;D<=11;D++){
 const E=bank(n,D);
 if(E.length!==Math.ceil(n*D/2))throw Error([n,D,E.length]);
 let least=Infinity;
 for(let S=1;S<(1<<n)-1;S++){
  let cut=0;for(const [a,b] of E)cut+=((S>>a)^(S>>b))&1;
  least=Math.min(cut,least);cuts++;
 }
 if(least!==D)throw Error([n,D,least]);
}
console.log({cuts});

```
