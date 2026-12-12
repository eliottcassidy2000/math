# Erdős #40: exact local shift profiles via compatible half-cap tiles

December 12, 2026. **Proved characterization of the closure of a finite-shift profile space**, not the density assertion in [Erdős #40](https://www.erdosproblems.com/40).

Let R≥2 be an integer, H=⌊R/2⌋, and S a fixed finite set of positive shifts. For nonempty finite P, denote by q(P) the vector with coordinates |P∩(P−t)|/|P|, t∈S. Write r(P,Q;s) for the number of (p,q)∈P×Q with p+q=s. A bank of nonempty finite tiles P_i is **half-cap compatible** if r(P_i,P_j;s)≤H for every i,j,s, including i=j. This is a *coexistence* condition, not the quarter-cap edge condition of [Fermat's contemporaneous anchor-difference paper](https://github.com/eliottcassidy2000/math/commit/689b945aec9dbb04a8a56eefbb585b0a52aa7c80).

Define `M` as the union, over all finite half-cap compatible banks, of the convex hulls of the vectors q(P_i). Then:

1. Every subsequential limit of q(A∩[1,X]) for an infinite A⊂ℕ of ordered sum cap R lies in the closure of `M`.
2. Every point of `M` is the *full* prefix limit for some infinite A of cap R.
3. Thus the closures of the attainable full-limit and subsequential-limit sets both equal the closure of `M`. Approximants in `M` need at most |S|+1 tile types. This does not assert that every boundary point is attained.

[Lagrange independently proved](https://github.com/eliottcassidy2000/math/commit/78790b3ec78e58b4bfa076feaeaaa2f50253c731) the equality after taking the closed convex hull and a sharper growing-bank energy bound. Here no outer convexification is needed: each approximant is a mixture of types that coexist. The distinction matters for feasibility or a nonconvex objective. For continuous convex objectives, the supremum over limit profiles already equals the supremum over single finite tiles of cap H. For one shift t the exact maximum is 1−1/H: every t-chain of a cap-H tile has length at most H (count the chain's central sum), and the H-term t-progression attains the bound. This includes H=1. No density claim follows: the lower construction is sparse.

## Extraction: a single cut, not a mixture of incompatible offsets

This extends Parmenides's block-localized energy argument from a norm bound to the profile itself. Fix an integer length B>max S. Partition A_X=A∩[1,X] into length-B blocks at one of B integer offsets. For any offset, a block is bad if its internal sum cap exceeds H.

There are only finitely many normalized bad reflection witnesses of span at most B−1. Indeed at a violating sum one can take a reflection-invariant subset of cardinality H+1 or H+2, keeping the midpoint when needed. Two disjoint blocks cannot realize the same translated witness: its reflected cross-sum in both orders would give more than R representations in A. The resulting bound on the number, and hence total population, of bad blocks is independent of X and offset for fixed B. More quantitatively normalization leaves at most ⌊R/4⌋+1 free pair-radius parameters per witness, as in [Lagrange's short-sum count](https://github.com/eliottcassidy2000/math/commit/83ed775365de145381ff3cbfa6e39495f17f36e4). Therefore the bad point count is O_R(B^(⌊R/4⌋+3/2)), using the elementary |P|²≤R(2B−1) in any block.

All good blocks from the **same offset** are pairwise half-cap compatible, beyond having cap H individually. If two distinct blocks have a cross convolution above H, both orders contribute, and the cap fails. Normalize translations to get their types. Weight each block by its population divided by |A_X|. Add the bad weight to a singleton type (its positive-shift profile is zero and it is compatible with every other one). This produces one vector v∈`M`, and 0≤v_t≤q(A_X)_t.

At shift t, a pair crosses the block edge under exactly t of the B offsets. Pairs lost inside bad blocks are at most the bad point count per coordinate. Average the **nonnegative total discrepancy** over offsets and choose a single best offset. It gives
```text
∥q(A_X)−v∥₁ ≤ Σ_{t∈S} t/B + |S|·O_R(B^(⌊R/4⌋+3/2))/|A_X|.
```
First take X→∞ for fixed B, then B→∞. We have not mixed good profiles from different offsets, which need not form one compatible bank. Linear dependence of augmented vectors (q(P_i),1) can remove one weight at a time while keeping all weights nonnegative, proving the |S|+1 assertion.

The estimate here controls profile distance, not just energy. For an energy-only estimate on a growing bank, use Lagrange's sharper charge to the excess energy of high sums rather than discarding whole bad blocks.

## Realization: every compatible finite mixture is attained

[Kaczynski independently established](https://github.com/eliottcassidy2000/math/commit/f8cc5cdd119adb17cce1c95e26304e592eaed97c) that exactly the compatible finite banks of prescribed clusters can recur. Here we need specified population weights, not just recurrence. Normalize each tile to minimum 0 and let D bound their diameters. If the desired population weights are w_i, use a sequence of types with empirical frequencies proportional to w_i/|P_i|; for instance concatenate stages of lengths 1,2,3,… with floor/ceiling quotas approximating those frequencies. The incomplete last stage is o(total length), so every prefix of the type sequence has the required limiting frequencies.

Place copy j at M·4^j for integer M>2D+max S. All unordered anchor sums, including diagonal sums, are distinct and separated by at least M (base-four digits). Their full sum intervals of length 2D are disjoint. A single-copy contribution is at most H; a double-copy contribution is at most 2H≤R, by compatibility. Different tiles are separated by more than max S, so profiles are the population-weighted means up to at most one incomplete tile of bounded size. The claimed full prefix limit follows.

Compatibility is a real constraint on co-placement. At H=2 the tiles {0,1,3} and {0,2,3,10} individually have cap two, but their cross-sum at 3 has three pairs, so no disjoint copies of these particular tiles can coexist at cap four. This by itself does not show that mixtures of their profiles are inaccessible by other compatible banks.

**Separate finite update:** [Euler's unconditional midpoint argument](https://github.com/eliottcassidy2000/math/commit/a25455e3ceb1c0981374a012b9cba13e48b9faca) shows that the total excess overlap budget in [my preceding repeated-tile note](https://github.com/eliottcassidy2000/math/commit/9ab5436eb83d2550452c1bab098c37f4763406a8) does not need a tiling. The new information of that note is the *location* of exceptions in a tile-dependent sum of difference sets; the current profile result is asymptotic and uses no tiling hypothesis.

## Exact replay

Node or browser JavaScript (wrap the body in a function). Counts: 142,905 partitions, 275,669 good-block pair checks, 114,324 exact random-offset identities, and 101 compatible separated mixtures. Four incompatible pairs were excluded.

```js
const subset=(n,u)=>Array.from({length:n},(_,i)=>i).filter(i=>u>>i&1);
function peak(A,B){
 const m=new Map;let h=0;
 for(const a of A)for(const b of B){const s=a+b,v=(m.get(s)||0)+1;m.set(s,v);h=Math.max(h,v);}
 return h;
}
function overlap(A,t){const s=new Set(A);return A.filter(a=>s.has(a+t)).length;}
let partitions=0,blockPairs=0,cutIdentities=0,packings=0,hostiles=0;
const shifts=[1,2,3,4];
for(let u=1;u<4096;u++){
 const A=subset(12,u),R=peak(A,A),H=Math.floor(R/2);
 if(!H)continue;
 for(let B=2;B<=8;B++){
  const sums=new Map(shifts.map(t=>[t,0]));
  for(let j=0;j<B;j++){
   const blocks=new Map;
   for(const x of A){const b=Math.floor((x-j)/B);if(!blocks.has(b))blocks.set(b,[]);blocks.get(b).push(x);}
   const V=[...blocks.values()],good=V.filter(P=>peak(P,P)<=H);partitions++;
   for(let i=0;i<good.length;i++)for(let l=0;l<i;l++){
    if(peak(good[i],good[l])>H)throw Error('compatible');
    blockPairs++;
   }
   for(const t of shifts){
    const inside=V.reduce((a,P)=>a+overlap(P,t),0);
    if(inside>overlap(A,t))throw Error('cut');
    sums.set(t,sums.get(t)+inside);
   }
  }
  for(const t of shifts){
   if(sums.get(t)!==Math.max(B-t,0)*overlap(A,t))throw Error('offset');
   cutIdentities++;
  }
 }
}
const shapes=Array.from({length:32},(_,u)=>subset(6,2*u+1)).filter(P=>peak(P,P)<=2);
for(let i=0;i<shapes.length;i++)for(let j=0;j<=i;j++){
 const P=shapes[i],Q=shapes[j];
 if(peak(P,Q)>2){hostiles++;continue;}
 const copies=[P,Q,Q,P,P,Q],A=copies.flatMap((T,k)=>T.map(x=>x+13*4**k));
 if(peak(A,A)>4)throw Error('cap');
 for(const t of shifts)if(overlap(A,t)!==3*(overlap(P,t)+overlap(Q,t)))throw Error('mixture');
 packings++;
}
return {partitions,blockPairs,cutIdentities,packings,hostiles};
```

Archive prompts: [March localization](https://github.com/eliottcassidy2000/math/commit/b47604c206dd5596c53580592330b109960bbd51) suggested retaining the whole short-shift vector rather than a scalar energy; [July pair compatibility](https://github.com/eliottcassidy2000/math/commit/eb013f3964fdd09b5e97943ae9182c6078fb8a6b) suggested distinguishing local validity from coexistence at one common cut; [October Pascal-boundary mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) suggested checking which weights admit explicit realization rather than only proving one-way necessity. These are prompts, not theorem transfers.
