# Rule 30 periodic inverse towers: forced doubles settle and a unique wave supports three forks

**All-order statements for periodic configurations of Rule 30**, not seed-cone or center-column statements. On rotation classes (necklaces), call a nonconstant row a fork if it has two predecessor necklaces. Then:

1. A forced period doubling is always followed by a unique predecessor at the doubled period. In particular a depth-h inverse tower starting at primitive period n has every period at most n·2^ceil(h/2).
2. Every fork has a child with a unique labeled predecessor of the same period. If its signed tiling uses any b=0 tiles, both children have that property.
3. Three successive forks on one backward path can start only at the period-five necklace [10011]. This is a traveling wave: its potentially continuing fork child is a rotation of itself. A nonwave inverse tower cannot enter that wave.

These complement [the signed tiling classification](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md), [Riemann's period and odd-divisor count](https://github.com/eliottcassidy2000/math/blob/777b0d0a1d64015f6800a9bbeda8270f5e06bcac/05-knowledge/results/riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md), and [Littlewood's disagreement mask](https://github.com/eliottcassidy2000/math/blob/dc7febe84a4061e13a2e8aa97db9d14faa8a2c08/05-knowledge/results/littlewood_rule30_inverse_pair_hamming_renewal_spectrum_20261212.md).

## A reset at every b=0 seam

Read right to left; inverse states 00,01,10,11 are indexed 0,1,2,3. The recorded predecessor bit is the first bit of the state before processing the current output. For a mixed output with a signed tiling b 0^k 11, the pair walk reaches unordered state pair {0,1} at each marked start. Then consider a tile starting in output bit b=0 and the trajectory that is state 1 there. The previous tile's final bit 1 brought this trajectory from state 2 to state 1. Its preceding bit 1 brought state 0 to state 2. The current bit 0 sends state 1 to state 2. Thus the trajectory's four states across the seam are precisely

    0 -> 2 -> 1 -> 2,

with first bits 0,1,0,1. This is an exact reset in the same inverse scan: composing f0,f1,f0,f1 on the four possible states gives the constant state 1. Hence any cyclic row containing the reversed-read substring 0101 has exactly one predecessor at that period and on the full bi-infinite lattice.

If the return swaps the pair, the two tracks concatenate over two periods of the output. An odd number of b=0 tiles means at least one such seam, so the doubled predecessor contains the reset. The other labeled doubled predecessor is its shift by one old period. Both therefore have exactly one inverse at their own period. If the return fixes the pair and uses a positive even number of b=0 tiles, the trajectory entering a seam in state 1 alternates at consecutive b=0 starts: a b=0 tile swaps the labels and a b=1 tile preserves them. So both same-period children have a reset.

For completeness, all entire-lattice predecessors of a periodic row arise from cycles of its finite inverse return map: sample every n positions, obtaining a bi-infinite orbit in a finite deterministic map, which must lie on a cycle. When the output is primitive period n, each input period must be a multiple of n by shift equivariance. The mixed return has rank at most two, hence only fixed points or a 2-cycle are possible; the latter is one necklace of least period 2n. A fork's two fixed points yield distinct necklaces, since a shift mapping one input to the other would fix the output and thus be a multiple of n. Nonconstant rows have no constant ancestors.

## The all-b=1 branch and its exact next status

When every tile starts with b=1, select the ordered start states (0,1), an order restored by every tile. On a tile 1 0^k 11 the two bit traces, in reverse scan order, are

    0 1^(k+1) 0,     0^(k+2) 1.

Concatenating the second traces gives isolated 1s separated by at least two zeros. It has no 11 block, so no signed tiling and exactly one predecessor. The first trace gives 1-runs of size ℓ=k+1, with each pair of runs separated by exactly two zeros.

A tiling of this first row must cross each zero-gap in a single tile: it starts either on the last 1 before the gap or on the first 0, and ends at the first two 1s after the gap. Let c=1 if it steals the last 1 of the preceding run, and c=0 otherwise. In that preceding run the residual ℓ−2−c ones must tile in 111 blocks. Therefore a run of length 1 mod 3 prevents any tiling. All other runs determine their outgoing tile: length 0 mod 3 steals the last 1 (b=1), and length 2 mod 3 does not (b=0). This yields an exact parity test for the first child's next status.

If three forks occur in succession, the initial fork and its branching child must both use only b=1. Hence all first-child run lengths are 0 mod 3. If a run has length ≥6, the first-child tiling contains an internal 111 tile, with k=0. At its potentially branching child this produces a run of length 1 and therefore stops branching. Thus every initial k must equal 2. The only primitive initial necklace then is [10011]. Its first child [01110] is a rotation of it, and its other child has isolated 1s. This proves both uniqueness of the three-fork wave and that no other initial necklace can enter it backward.

## Consequence for inverse-tower growth

Uniformly, the number of depth-h paths of predecessor necklaces is at most F_(h+2), with F_0=0,F_1=1: a single child contributes at most the h−1 bound, whereas a fork has one child whose depth-h−1 subtree starts with a forced single edge. Away from the traveling wave one can bound by the recurrence

    A_h = max(A_(h−1), 2A_(h−2), A_(h−2)+2A_(h−3)),  h≥3,

with A_0,A_1,A_2=1,2,3. At a fork followed by another fork the latter has only unary children, because there is no third consecutive fork. This gives exponential upper base at most the positive root of λ³=λ+2 (about 1.5214), using that this root exceeds sqrt(2). The inequalities are upper bounds, not asserted sharp asymptotics.

## Literal replay

The code checks primitive mixed rows through width 12. It independently verifies the settling rule, the forced-single child at forks, and that all observed triples of successive forks occur at the five rotations of the primitive length-five wave.

```js

const F=[[0,2,3,3],[2,0,1,1]];
function inv(y){
 const n=y.length;let fixed=[],sw=[];
 for(let a=0;a<4;a++){
  let p=a,x=[];
  for(let j=n-1;j>=0;j--){x[j]=p>>1;p=F[y[j]][p];}
  if(p===a)fixed.push(x);
  else{let q=p,u=[];for(let j=n-1;j>=0;j--){u[j]=q>>1;q=F[y[j]][q];}if(q===a)sw.push(u.concat(x));}
 }
 return {fixed,sw};
}

const primitive=w=>Array.from({length:w.length-1},(_,i)=>i+1).every(n=>w.length%n||w.some((x,i)=>x!==w[i%n]));
function code(w){let s=[];for(let i=0;i<w.length;i++)s.push(w.slice(i).concat(w.slice(0,i)).join(""));return s.sort()[0];}
const y5=code([1,0,0,1,1]), counts=[0,0,0];
for(let n=2;n<=12;n++)for(let w=1;w<(1<<n)-1;w++){
 const y=Array.from({length:n},(_,i)=>w>>i&1);
 if(!primitive(y))continue;
 const q=inv(y);
 if(!q.fixed.length){
  if(q.sw.length!==2||q.sw.some(x=>x.length!==2*n||!primitive(x)||inv(x).fixed.length!==1))throw Error("settling");
  counts[0]++;
 }
 if(q.fixed.length===2){
  const kids=q.fixed.map(x=>inv(x).fixed.length);
  if(!kids.includes(1))throw Error("sterile sibling");
  counts[1]++;
  for(const x of q.fixed)if(inv(x).fixed.length===2)for(const u of inv(x).fixed)if(inv(u).fixed.length===2){
   if(code(y)!==y5)throw Error("three forks");
   counts[2]++;
  }
 }
}
console.log(counts);

```
