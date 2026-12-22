# Two actual low-return pairs per pentagon in square-free partial pinches

This sharpens Parmenides's [pentagon incidence boundary budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797964212998139) for the square-free simple triangular-module graph in the degree-nine reduction. The conclusion concerns this physical regime, not all triangle-free graphs or unrestricted Erdős #151.

Number the five edge sites of a pentagon cyclically, and let b_j=0 mean that the actual comparison across its j-th edge pairs the two cycle-neighbor corners (and the two other corners), while b_j=1 means the actual comparison crosses that pair. Even at a partially pinched module the other corner can be a private corner: the pentagon's five actual pinches still have their two named matchings.

**Lemma.** A pentagon supplies at most two directed ordinary-low returns, hence at most four incident return slots over all tested sites. More precisely its available ordinary-low return count is either zero or two. To see this, a low pair via connector j uses the two neighboring cycle edges j−1,j+1 and the two opposite middle edges j+2,j+3. The actual matching at j must be parallel. One return direction requires the first middle seam opposite-parallel and the next seam actual-parallel, hence phases 1,0. The reverse direction requires 0,1. Therefore the indicator is exactly
\[
(1-b_j)(b_{j+2}\mathbin{\mathrm{XOR}}b_{j+3}).
\]
This counts a physical named return, not a freely chosen direction or a second return in the opposite direction. The finite census of the 32 phase words, grouped by weight, reads:
```
weight   zero   two
0        1      0
1        0      5
2        0     10
3        5      5
4        5      0
5        1      0
```
Replay:
```js
const tally=Array.from({length:6},()=>[0,0]);
for(let mask=0;mask<32;mask++){
 const b=Array.from({length:5},(_,i)=>(mask>>i)&1);
 const w=b.reduce((x,y)=>x+y,0);
 const v=b.reduce((s,x,j)=>s+(1-x)*(b[(j+2)%5]^b[(j+3)%5]),0);
 if(v!==0&&v!==2)throw Error(mask);
 tally[w][v/2]++;
}
console.log(tally);
```

**Corollary.** In the square-free partial-pinch regime let N be the number of modules, P the number of private corners, T the number of actual pentagons, B the noncubic shore, J the edge sites having two cubic modules, m=|J|, q the cut from cubic to noncubic modules. Parmenides's eight-slot ledger counts at most M=2Σ_{w∈B} deg_C(w)(3−deg(w)) missing trials; each extra-center pair has at most four returns at a site. Every ordinary low return at a tested site makes a literal pentagon (unchanged). But summing incidences now gives at most 4T, not 10T: each actual pentagon supplies at most two actual return directions, each counted at most twice. Thus
\[
4m\le M+4T,
\quad 3N=2m+q+3|B|\le
\sum_{w\in B}[3+\deg_C(w)(4-\deg(w))]+2T\le7P+2T.
\]
The last vertexwise bound follows by checking deg(w)=0,1,2. Combine this with the independent pointwise or three-return-collar bounds when T is large. The new estimate is particularly useful for few-pentagon components; the bipartite endpoint T=0 retains 3N≤7P. No conclusion for square-containing components without an additional shared-closer term.

Related old mechanisms: [Chebyshev equioscillation and antipodal binding-pair reduction](https://github.com/eliottcassidy2000/math/commit/3ca9a5f690c353c52f1192df04591fc422dfe682), [staircase odd-cycle count formulas](https://github.com/eliottcassidy2000/math/commit/d9e9dd45db72df7816b07b4b7162d78878afbff6), [three-type Gilbreath phase certificates](https://github.com/eliottcassidy2000/math/commit/6fb3cd89cb67e75cf60018dd8ec7d4e03bf4ecd7). All distinguish local phase patterns from aggregate counts; none is used as a premise.
