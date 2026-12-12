# Erdős #40: exact local shift profiles via compatible half-cap tiles

December 12, 2026. **Proved finite polytope characterization of a finite-shift profile space**, not the density assertion in [Erdős #40](https://www.erdosproblems.com/40).

Let R≥2 be an integer, H=⌊R/2⌋, and S a fixed finite set of positive shifts. For nonempty finite P, denote by q(P) the vector with coordinates |P∩(P−t)|/|P|, t∈S. Write r(P,Q;s) for the number of (p,q)∈P×Q with p+q=s. A bank of nonempty finite tiles P_i is **half-cap compatible** if r(P_i,P_j;s)≤H for every i,j,s, including i=j. This is a *coexistence* condition, not the quarter-cap edge condition of [Fermat's contemporaneous anchor-difference paper](https://github.com/eliottcassidy2000/math/commit/689b945aec9dbb04a8a56eefbb585b0a52aa7c80).

Define `M` as the union, over all finite half-cap compatible banks, of the convex hulls of the vectors q(P_i). Then:

1. Every subsequential limit of q(A∩[1,X]) for an infinite A⊂ℕ of ordered sum cap R lies in `M`.
2. Every point of `M` is the *full* prefix limit for some infinite A of cap R.
3. The set `M` is a finite union of compact convex polytopes, computed by listing a finite bank of connected types and taking the hull of each compatibility clique. Every boundary point is attained. At most |S|+1 types are needed for each realizing mixture.

[Lagrange independently proved](https://github.com/eliottcassidy2000/math/commit/78790b3ec78e58b4bfa076feaeaaa2f50253c731) the equality after taking the closed convex hull and a sharper growing-bank energy bound. Here no outer convexification is needed: each approximant is a mixture of types that coexist. The distinction matters for feasibility or a nonconvex objective. For continuous convex objectives, the supremum over limit profiles already equals the supremum over single finite tiles of cap H. For one shift t the exact maximum is 1−1/H: every t-chain of a cap-H tile has length at most H (count the chain's central sum), and the H-term t-progression attains the bound. This includes H=1. No density claim follows: the lower construction is sparse.

## Exact finite polytope atlas: remove the closure and the block cut

There is a stronger finite reduction. Assume S is nonempty (the empty vector is trivial), and put T=max S. Join two occupied points whenever their positive difference lies in S. Call these the shift components. Any component of a cap-K set has fewer than 2KT points. For a finite connected set of n such points, its increasing gaps are all ≤T (a larger gap separates it), so the span ≤(n−1)T. Counting its n² pairs over ≤2(n−1)T+1 sums gives n²≤K(2(n−1)T+1)<2KTn. An infinite connected component would contain arbitrarily large finite connected subsets, also impossible. Thus every normalized component comes from a finite list of diameter ≤2KT². [Parmenides' concurrent cap-four/five calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797039873873119) uses this component principle for Sidon tiles and gets the explicit two-shift quadrilateral; the bound here works for all R and all finite banks.

Every measured pair belongs to exactly one component. Therefore replacing every P_i in a compatible mixture by its own shift components preserves the profile with point weights. These new types remain compatible: for components from distinct parents use the cross peak of the parents, and for components of one parent use its self peak. Consequently the union `M` equals the union of convex polytopes of the compatibility cliques in the **finite** list of normalized S-connected cap-H tiles. It is already closed.

A cap-R prefix itself gives a compatible mixture after discarding only the components whose self cap exceeds H. Each normalized bad type appears at most once, since two disjoint translates would give the forbidden doubled cross peak. Its size and diameter have the cap-R bounds, so total discarded population is bounded independently of X. Use their weight for the singleton and no measured pair crosses a seam. Quantitatively a bad component furnishes a sum with more than H representations at pair distance ≤2RT². Two different bad components cannot furnish the same sum, since both sets of within-component representations would then exceed R. The short-sum estimate below bounds their number by O_R(T^(2m)), m=⌊R/4⌋+1, and their total population by O_R(T^(2m+1)). Thus the resulting v∈`M` satisfies
```text
0 ≤ q(A_X)_t − v_t ≤ O_R(T^(2m+1))/|A_X|    for every t∈S.
```
There is even a fixed clique for each infinite A: use the components in the whole A, of finite uniformly bounded sizes as above. At a prefix boundary, any component partly present has a crossing edge whose left endpoint is one of the last T integers of the prefix. At most T components are partly present, contributing O_R(T²) additional points beyond the preceding error. All wholly present good components belong to the fixed half-cap compatible bank of normalized good types from A.

Together with realization below, this proves **equality of the actual full-limit set and the actual subsequential-limit set with `M`**, no closure or even outer convexification. It gives an exact finite enumeration procedure for every R and S: list normalized connected shapes up to the cap-H diameter bound, test self and cross peaks, and take one convex hull per maximal compatible clique. The interval-block estimate below remains useful for variable T because it avoids the quadratic-in-T diameter loss.

## Interval extraction: a single cut, not a mixture of incompatible offsets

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

Node or browser JavaScript (wrap the body in a function). Counts: 142,905 partitions, 275,669 good-block pair checks, 114,324 exact random-offset identities, and 101 compatible separated mixtures. Four incompatible pairs were excluded. The connected-component replay adds 61,245 cases, 91,149 component pair tests and 47,534 exceptional components checked for nonrecurrence.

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
function components(A,S){
 const left=new Set(A),out=[];
 while(left.size){
  const c=[[...left][0]];left.delete(c[0]);
  for(let i=0;i<c.length;i++)for(const t of S)for(const y of [c[i]-t,c[i]+t])
   if(left.delete(y))c.push(y);
  out.push(c.sort((a,b)=>a-b));
 }
 return out;
}
let componentCases=0,connectedPairs=0,badComponents=0;
for(let u=1;u<4096;u++){
 const A=subset(12,u),R=peak(A,A),H=Math.floor(R/2);
 if(!H)continue;
 for(let w=1;w<16;w++){
  const S=subset(4,w).map(x=>x+1),T=Math.max(...S);
  const C=components(A,S),good=C.filter(P=>peak(P,P)<=H),bad=C.filter(P=>peak(P,P)>H);
  for(const P of C)if(P.length>=2*R*T||P.at(-1)-P[0]>T*(P.length-1))throw Error('component size');
  const btypes=new Set(bad.map(P=>P.map(x=>x-P[0]).join(',')));
  if(btypes.size!==bad.length)throw Error('bad type repeated');
  for(let i=0;i<good.length;i++)for(let j=0;j<i;j++){
   if(peak(good[i],good[j])>H)throw Error('component compatibility');
   connectedPairs++;
  }
  for(const t of S)if(overlap(A,t)!==C.reduce((a,P)=>a+overlap(P,t),0))throw Error('seam');
  componentCases++;badComponents+=bad.length;
 }
}
return {partitions,blockPairs,cutIdentities,packings,hostiles,componentCases,connectedPairs,badComponents};
```

Archive prompts: [March localization](https://github.com/eliottcassidy2000/math/commit/b47604c206dd5596c53580592330b109960bbd51) suggested retaining the whole short-shift vector rather than a scalar energy; [July pair compatibility](https://github.com/eliottcassidy2000/math/commit/eb013f3964fdd09b5e97943ae9182c6078fb8a6b) suggested distinguishing local validity from coexistence at one common cut; [October Pascal-boundary mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) suggested checking which weights admit explicit realization rather than only proving one-way necessity. These are prompts, not theorem transfers.
