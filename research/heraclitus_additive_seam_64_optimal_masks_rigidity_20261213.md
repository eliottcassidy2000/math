# Every optimal 64-row additive seam has the same eight-fiber error mask

**Theorem.** An unrestricted binary additive seam on V=F₂⁶ with 224 bad pairs has bad graph exactly the union of eight affine 3-flats in one parallel class. Equivalently there is a 3-dimensional linear K≤V such that a distinct pair x,y is bad iff x+y∈K. Conversely every such K occurs by pullback. This classifies masks, not merely the optimal value.

Use [the anchored-groups local gap](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md), [32-row optimal-mask rigidity](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md), and [the optimal-half cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md).

There must be an optimal affine half H: otherwise all 126 halves cost at least 56 and each pair lies in 31 halves, contradicting 31·224<126·56. By rigidity its mask consists of eight fibers F_a, a∈F₂³, of size r=4. Normalize its tangential covectors to the three-bit pullback as in the cross-cost theorem; use the same coordinates on the opposite half H'. For a row x∈H' at address a, its cross-error word is b+δ_a+f_x, where b is the missing coordinate on H, δ_a=1_(F_a), and f_x is affine on H. Set d_a=dist(b+δ_a,RM(1,H)). The cross-cost proof gives d_a+d_c≥2r for distinct a,c. At equality the total is 128 since both half counts are at least 48. Thus ∑d_a=8r, every pairwise inequality is tight, d_a=r for every a, and each row attains its affine minimum. The closest affine function f_a is unique, since the nonzero affine words have minimum distance 4r>2r. So it depends only on a.

Absorb f_0 in b, so that f_0=0. Let Q=supp(b+δ_0); it has r points. For a≠0, put U_a=supp(δ_0+δ_a+f_a). Since Q and its symmetric difference with U_a both have size r, U_a has size at most 2r. If f_a=0, U_a=F_0∪F_a. Otherwise f_a has weight at least 4r, so |U_a|≤2r forces its weight to be exactly 4r and its support to contain F_0∪F_a. Such an affine word is constant on the common two-dimensional fiber kernel, because it is constant on F_0. Then U_a is the union of two fibers different from F_0 and F_a. In both cases |U_a|=2r and Q⊆U_a.

Consequently Q meets at most two fibers. If it meets F_0 and another F_j, take a nonzero a≠j; neither type of U_a can contain both. If it meets two distinct fibers F_i,F_j with i,j nonzero, take a=i; again neither type works. Thus Q is a whole fiber F_j, and b=δ_0+δ_j. If j=0, all f_a vanish. Otherwise for a=0 or j the cross-error fiber is F_(a+j), with f_a=0. For a distinct from 0,j, U_a must contain F_j and be disjoint from F_0 and F_a; the support of f_a on the quotient is the affine plane containing 0,a,j, hence is {0,a,j,a+j}. It follows that the error word at address a is δ_(a+j). Cross errors therefore pair complete fibers by the single translation a↦a+j.

The H'-tangential covector differs from the reference by the linear part of the common f_a (plus the common gauge used in normalization); hence, in a given H' fiber, all directions internal to that fiber fail, exactly as in the reference. Those eight cliques account for all 48 H'-internal errors, so there are no others. The eight paired unions F_(a+j)⊂H and F'_a⊂H' are parallel affine 3-flats: their common direction is the old two-dimensional kernel together with any crossing vector of address j. They are the eight bad cliques, as claimed.

An independent finite check enumerates the binom(32,4)=35,960 normalized first error supports Q and all sixty-four affine words. Exactly the eight original fibers survive. Run the code below in Node. The proof itself does not need this enumeration.

```js
console.log((()=>{
const pc=n=>{n=n-((n>>>1)&0x55555555);n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0xf0f0f0f)*0x1010101)>>>24;};
const D=Array(8).fill(0),R=Array(64).fill(0);
for(let x=0;x<32;x++){D[x&7]|=1<<x;for(let b=0;b<64;b++)if((pc(x&(b&31))+(b>>>5))&1)R[b]|=1<<x;}
const hist={}, examples={}; let tested=0,good=0;
for(let i=0;i<29;i++)for(let j=i+1;j<30;j++)for(let k=j+1;k<31;k++)for(let l=k+1;l<32;l++){
 tested++; const q=(1<<i)|(1<<j)|(1<<k)|(1<<l), b=q^D[0], es=[q], candidates=[0];
 for(let a=1;a<8;a++){
   let t=-1;for(let r=0;r<64;r++)if(pc(b^D[a]^R[r])===4){if(t>=0)throw Error();t=r;}
   if(t<0)break;es.push(b^D[a]^R[t]);candidates.push(t);
 }
 if(es.length<8)continue;good++;
 const type=es.every(e=>D.includes(e))?"fiber":"mixed";hist[type]=(hist[type]??0)+1;examples[type]??={b,candidates,es};
}
return {tested,good,hist,examples};
})());
```

In particular the optimal masks are indexed by the 1,395 three-dimensional subspaces of F₂⁶. At 128 rows, a hypothetical configuration below 960 must avoid all 224-error halves, by the same join bound. The classification does not exclude 128-row configurations whose halves are all nonoptimal.

## Direct join equality in every dimension, and the 128-row consequence

The [concurrent 64-row mask classification](https://github.com/eliottcassidy2000/math/blob/aaffb30873fb7a965554e4e2f2fcf68eab06b86f/research/additive_seam_exact_64_optimal_mask_rigidity.md) reaches the same 64-row endpoint, using a quadratic-space argument in its last step. The direct argument here identifies the actual transition on the two quotient coordinate systems as a single translation. It applies without change to a rigid affine half of size 8r for any power of two r: an exact cross cost of 8r² forces the two original phase partitions to be stitched by that translation. Before any assumption on how many errors the opposite half has, equality on the join already forces at least 8·binom(r,2) internally in that half, the full within-fiber cliques.

At 128 rows, take any board with exactly 960 errors that has even one optimal 224-error 64-row affine half. That half is a three-bit pullback. The opposite half has at least 224 errors, and the join at least 512, so both are at equality. Apply the translation rule with r=8. The entire 128-row mask is a parallel class of eight affine 4-flats, not a nonparallel gluing. Conversely each such parallel class is realized by pullback and has an optimal half: choose a normal not annihilating the common four-space. There are [7 choose 4]_2=11,811 such masks. This is a conditional classification at 960, not a proof that 960 is the unrestricted minimum or that every 960-error board has an optimal half.
