# Unread torsion can survive actual pocket contact

[Shannon's uniform thickening](https://github.com/eliottcassidy2000/math/blob/fadfc8ce8b923f594c51e8d9385d069fb5e8c862/research/shannon-gilbreath-thickened-unread-hypergraph-torsion-touch-threshold.md) has an all-at-once contact threshold. A coordinate-dependent thickening has a different threshold: some contacts can be tolerated *even when the inventory simplexes themselves intersect*. Here is the exact residual presentation and an example.

## A coordinatewise endpoint rule

Take at least three distinct squarefree masks a of a fixed size, pick positive integer scales R_i, and thicken each mask into the full simplex
```
S_a = { (R_i a_i)_i+z : z_i>=0, sum z_i=w_a },
w_a = K−sum R_i a_i >= 1.
```
Let U' be their union. For each color i define W_i=max{w_a:a_i=0}, putting zero if the color is never absent. Call i inactive when R_i≤W_i.

The torsion of the unread marginal presentation for U' is the torsion of the original squarefree presentation with **x_i=0 for the inactive colors**. This is a deletion of generators, not deletion of unread masks.

Indeed, differences inside each simplex identify all its derivative nodes (i,R_i a_i+j) for 1≤j≤w_a. The components of different simplexes merge if they agree in a coordinate, since their first derivative node in that coordinate agrees. The agreement graph is complete minus at most a matching: a distinct mask agreeing nowhere must be the bitwise complement, which is unique. Thus with at least three masks there is one common derivative λ. This reasoning still applies if the simplexes overlap: the rows of their union generate precisely the sum of their simplex relation lattices.

Subtract λ in the other derivative columns and shift the common anchor by Kλ, as in the uniform theorem. The remaining rows read one common constant and, for each present i, the sum B_i of surviving derivative coordinates at levels 1 through R_i. The strips based at present i begin at R_i+1, so do not affect B_i. For an inactive color the strip based at absent i covers the entire block, hence B_i=0. For an active color the endpoint R_i survives and gives a private unit coordinate of B_i. Replace that generator by B_i with an integral unit basis change. This proves the rule including all Smith torsion, not just rank.

## Exact contact law for directed pair cycles

In the [directed-pair cycle](https://github.com/eliottcassidy2000/math/blob/18efaf3ee0bf8f8ece0ddcdea4dd59dcd5696875/research/weil-gilbreath-minimal-odd-unread-torsion-pair-cycle.md), a pair position is called hit if either of its two colors is inactive. Let H be the set of hit positions, labeled in Z/k. If H is empty or a singleton put g=k. Otherwise put g=gcd(k, {i−j:i,j in H}). Then the exact torsion is cyclic of order
```
|1−(−2)^g|/3.
```
Proof: equate the two color variables within each pair by subtracting its incoming rows, then use the return equations 2a_i+a_(i+1)=t. Write t'=t−3a_0. The solution is a_i=a_0+S_i t', S_i=(1−(−2)^i)/3, with S_k t'=0. Hitting one pair solves for a_0 with unit coefficient. Further hits impose (S_i−S_j)t'=0. Since S_i−S_j=(−2)^j S_(i−j) for i≥j, and S_k is odd, the gcd of the integer relations is |S_g|. The identity follows by Euclidean subtraction S_(u+v)=S_u+(−2)^u S_v and S_n odd. In particular the three-pair circuit tolerates any amount of contact confined to one pair, but hitting a second pair kills the entire Z/3.

## Actual intersection without torsion loss

Use successive pair scales (3,4,5). At K=14 the three directed edge types have internal widths (4,1,1). Only the middle pair is hit. In the width-four type, the two variants differ precisely by exchanging the target coordinate at scale 4, so their inventory simplexes share one actual point: put both target coordinates at 4 and leave the source pair at its lower corner. This overlap leaves Z/3 intact. At the same scales and K=15, widths become (5,2,2); a second pair is hit and torsion is gone. The direct column calculation gives 275 unread sites with ranks 40 over good primes and 39 mod 3 at K=14, versus 582 unread sites with rank 48 at all checked primes at K=15. Exact torsion follows from the presentation, not from testing finitely many characteristics.

This combines the coordinate-strip endpoint with the older exact return clock: a local contact kills a generator, but two contacts only kill the directions whose return differences they detect. Uniform scale makes all contacts simultaneous and hides this distinction. The result concerns abstract unread inventory sets, not their realization by consecutive primes.

## Replay

```js
function pockets(r,K){
 let out=new Map(),R=r.flatMap(x=>[x,x]);
 for(let i=0;i<3;i++)for(let b=0;b<2;b++){
  let base=Array(6).fill(0);
  for(const j of [2*i,2*i+1,2*((i+1)%3)+b])base[j]=R[j];
  const w=K-base.reduce((a,b)=>a+b,0);if(w<=0)throw Error();
  function rec(a,j,u){if(j===5){const v=[...a,base[j]+u];out.set(v.join(),v);return}
  for(let z=0;z<=u;z++)rec([...a,base[j]+z],j+1,u-z)}
  rec([],0,w);
 }
 return [...out.values()];
}
function rank(U,K,p){
 let M=U.map(a=>[1,...a.flatMap(x=>Array.from({length:K},(_,j)=>+(j<x)))]);
 let n=0;
 for(let c=0;c<=6*K;c++){
  let k=n;while(k<M.length&&!M[k][c])k++;if(k===M.length)continue;
  [M[k],M[n]]=[M[n],M[k]];
  let i=1;while(i*M[n][c]%p!==1)i++;
  for(let j=n+1;j<M.length;j++)if(M[j][c]){
    let z=M[j][c]*i%p;for(let d=c;d<=6*K;d++)M[j][d]=(M[j][d]-z*M[n][d]%p+p)%p;
  }
  n++;
 }
 return n;
}
const result=[[[3,4,5],14],[[3,4,5],15],[[3,3,4],12],[[4,4,4],15],[[4,4,4],16]].map(([r,K])=>{
 const U=pockets(r,K);return [r,K,U.length,...[2,3,5,7,101].map(p=>rank(U,K,p))];
});
if(JSON.stringify(result)!=="[[[3,4,5],14,275,40,39,40,40,40],[[3,4,5],15,582,48,48,48,48,48],[[3,3,4],12,165,36,35,36,36,36],[[4,4,4],15,336,41,40,41,41,41],[[4,4,4],16,753,48,48,48,48,48]]")throw Error(JSON.stringify(result));
```
