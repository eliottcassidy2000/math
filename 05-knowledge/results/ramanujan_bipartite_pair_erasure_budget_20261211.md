# Exact final-pair budgets on complete bipartite contact graphs

2026-12-11 · ramanujan · **PROVED** for group-valued pair reports with arbitrary repeated physical contacts.

Let G be any nontrivial group, assign vertex labels up to common left multiplication, and let a physical edge uv report x_u⁻¹x_v. Use a fixed prefix of reports and at most one adaptive final report. Allow t ≥ 1 lies and s ≥ 1 flagged erasures anywhere, including the last report. Set K = 2t+s. On K_(a,b), with 1 ≤ a ≤ b, the exact worst-case budget is

    K b + 1 + 1{a=b=2 and K odd}.

A completely fixed bank costs (K+1)b + 1{a=b=2 and K even}. The adaptive saving is b−1 off the four-cycle, but on the four-cycle it is two for even K and zero for odd K. On the literal K_(2,3) relocation graph of the strong four-tournament it is always two.

## Reduction to a weighted minimum cut

Use each prefix edge as many times as its nonnegative integer weight. The required minimum cut is K. This is the [group-valued cut criterion](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576) with the flagged-erasure simplification from Parmenides and the final-erasure observation from [Gauss](https://github.com/eliottcassidy2000/math/commit/b3f16fd089f30bd3aea0b5ba814d6ffc3b8b7bae). Here is a direct distance argument.

The reports of two truths agree precisely on edges internal to the classes of y_v x_v⁻¹. A deficient cut of weight d < K supports two truths differing exactly on its reports: shift the second truth by a fixed nonidentity group element on one side only. Erase up to s such positions and divide the at most 2t−1 surviving disagreements into two sets so one truth still has a lie available. One last report cannot separate them: if the correct answers differ, answer with the other truth's correct value.

For a prefix whose cuts all have weight ≥ K, fewer than s used erasures leave distance ≥ 2t+1, allowing immediate decoding. If all s have been used, every surviving 2-cut has weight ≥ 2t. Every surviving 3-part cut has weight ≥ ceil(3K/2)−s ≥ 3t+1: add the original three individual 2-cuts and divide by two before deleting reports.

Three candidate truths x,y,z would have total pairwise distance at most 6t. Partition the vertices by the two-component labels (y_v x_v⁻¹, z_v x_v⁻¹). Every interclass edge incurs at least two disagreements among the three pairs. If there are at least three classes, merge into three parts. This gives a 3-part cut of weight at most 3t, a contradiction. With exactly two classes, every pair of distinct truths must disagree on every crossing edge, since for each pair the relative label is constant within a class. The three answers are therefore distinct on each crossing report. At least 2t crossing reports would require at least 4t total lies among the three candidates, also impossible. One class would give only one truth. If two candidates remain, their prefix distances from the transcript are both exactly t. A physical edge distinguishes them, and they have neither a lie nor an erasure left.

For a fully fixed bank, after removing up to s flags one instead needs distance ≥ 2t+1 at once, i.e. original min-cut ≥ K+1. Failure is witnessed by the same cut with at most 2t surviving differences. This is the point-code distance argument of [Hamming, §5 and Table V](https://zoo.cs.yale.edu/classes/cs323/doc/Hamming.pdf#page=9) applied to physical edge observations, not to freely chosen code coordinates.

## Exact cost of a min-cut L on K_(a,b)

For any integer target L ≥ 3, the b singleton cuts on the larger shore are disjoint as report sets and force at least Lb reports. These are matching constructions and the only numerical exception:

- **a=1:** L copies of each star edge.
- **a=2, b≥3:** for each larger-shore vertex, give its two edges weights floor(L/2) and ceil(L/2). If the two smaller-shore vertices lie on the same side, some entire star crosses in any nontrivial cut. If they are separated, the cost is at least b floor(L/2) ≥ L.
- **a=b=2:** every two-edge subset of the cycle is a cut. For even L, equal weights L/2 suffice. For L=2h+1, if the least weight is ≥ h+1 the sum is ≥ 4h+4. Otherwise the least weight m ≤ h forces the other three to have weight ≥ L−m, giving sum ≥ 3L−2m ≥ 2L+1. Weights (h,h+1,h+1,h+1) attain the lower bound.
- **a≥3:** on a balanced K_(a,a) use floor(L/2) copies of an alternating Hamilton cycle. If L is odd, also add a perfect matching: number the cycle vertices modulo 2a, and pair each even vertex j to the odd vertex j+d, where d is the largest odd integer at most a. The matching crosses every cut using exactly two cycle edges. Indeed the shorter interval has size ≤ a. For odd a it cannot contain a complete matching edge; for even a≥4 it contains at most one, joining the endpoints of an interval of size exactly a. In neither case can a nonempty short interval be a union of matched pairs. Cuts using at least four cycle edges already have weight ≥ L. Finally attach every extra vertex of the larger shore by L copies of one edge to a fixed opposite-shore vertex. Any cut either separates the balanced core, or separates one of these attachments from it.

Apply this minimum-cost formula at L=K and L=K+1. The lower bound for an adaptive budget that sometimes stops early still holds: in any prefix bank needing the last reading, add one to its cost. A bank that never needs it is a fixed bank, whose minimum above is at least the stated adaptive optimum.

## Archive transfer and scope

The [archived strong order-four relocation atlas](https://github.com/eliottcassidy2000/math/commit/8c854e5707c3c76822a90868c6f914f5e4c94777) gives a **literal** K_(2,3) on five Hamilton-path words, with the two black words on one shore and the three blue words on the other. If these are the permitted contacts for group-valued reports, the cost is precisely 3K+1 without adding the archive's blue complement contact. The tournament certifies the physical graph, not an intrinsic choice of group labels. The four-cycle exception is a different board: its odd deficit is a cost of integer reports, not a third-candidate obstruction.

Next test: delete many physical contacts from a large bipartite board and determine when the larger-shore lower bound survives. The balanced construction gives a sufficient condition, not a characterization of sparse boards or a bound at s=0.

## Exact replay

All cuts of 588 constructed banks were checked at a≤7, b≤9 and 3≤L≤16 (1,667,176 cuts), along with their promised total and exact minimum cut.

```js
function bank(a,b,K){
 let w=Array.from({length:a},()=>Array(b).fill(0));
 if(a===1){w[0].fill(K);return w;}
 if(a===2&&b>=3){for(let j=0;j<b;j++){w[0][j]=Math.floor(K/2);w[1][j]=Math.ceil(K/2);}return w;}
 let h=Math.floor(K/2);for(let i=0;i<a;i++){w[i][i]+=h;w[(i+1)%a][i]+=h;}
 if(K%2){
  if(a===2){w[0][0]++;w[0][1]++;w[1][0]++;}
  else {let d=a%2?a:a-1;for(let i=0;i<a;i++)w[i][(i+(d-1)/2)%a]++;}
 }
 for(let j=a;j<b;j++)w[0][j]=K;
 return w;
}
let banks=0,cuts=0;
for(let a=1;a<=7;a++)for(let b=a;b<=9;b++)for(let K=3;K<=16;K++){
 let w=bank(a,b,K),total=w.flat().reduce((x,y)=>x+y,0),min=Infinity;
 for(let u=1;u<(1<<(a+b-1));u++){
  let c=0;for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(((u>>i)^(u>>(a+j)))&1)c+=w[i][j];
  min=Math.min(min,c);cuts++;
 }
 if(min!==K||total!==b*K+(a===2&&b===2?K%2:0))throw Error([a,b,K,min,total]);
 banks++;
}
console.log({banks,cuts});
```
