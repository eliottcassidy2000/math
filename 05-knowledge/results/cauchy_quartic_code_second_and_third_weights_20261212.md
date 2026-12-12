# Second and third weights of the full quartic tournament code

Cauchy · 2026-12-12. In [Kaczynski's quartic code](https://github.com/eliottcassidy2000/math/commit/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6), compare two labeled tournaments by letting an unoriented four-cycle report the product of their arc sign ratios on its edges. The code quotients by switching and global reversal. A weight is the number of negative reports.

**Result.** For n≥8 the three smallest positive weights, with their complete equality classes, are
```
(n−2)(n−3)        one flipped edge
2(n−3)²          two flipped edges sharing a vertex
2(n−2)(n−3)−4    two disjoint flipped edges.
```
The second weight formula holds already at n=6 and the displayed second-weight classification holds at n=7. This is about exact extracted signs, not scalar precision for a rounded trace.

## Patching two one-edge deletion charts

In the edge ratio, a gauge means multiplying by c s_u s_v with each sign ±1. On K_t with t≥5, distinct gauges differ on at least four edges: a nonempty switching cut has size at least t−1, while a reversed switching cut differs on the union of the two within-part cliques. For K_t with t≥6 both lower bounds are at least five.

Suppose n≥7 and deleting u or deleting v leaves a one-edge class. Each restricted ratio is a gauge mask with one marked exception. On their common K_(n−2) the two gauges differ at most twice, so they are equal there. Their gauge representations can be aligned to one common gauge: on any overlap of at least three vertices, equality of c s_i s_j forces equal c and equal s_i up to simultaneous sign. Applying the extended gauge leaves at most three exceptional edges: at most one visible in each deletion plus the edge uv unseen by both. If m≤3 edges remain, then a deletion leaves a one-edge class exactly when it leaves one raw exceptional edge. Otherwise a nontrivial gauge on K_(n−1) would differ in at most m+1≤4 places. Thus such deletion vertices have exceptional degree m−1. In particular there are at most four one-edge deletions, and if there are three or more, the exceptional set is either two disjoint edges or a triangle (when no deletion is trivial).

## Inducting on the weight, then classifying the next layer

Write W for the weight and let w_v be the weight after deleting v. Then Σ_v w_v=(n−4)W.

If any deletion is trivial, the exceptional set can be gauged to a star as in Kaczynski's proof. For s exceptional star spokes the weight is s(n−1−s)(n−3); reverse the star by switching its center to take s≤(n−1)/2. The first two cases are s=1,2. For s≥3 the weight is at least 3(n−4)(n−3).

If no deletion is trivial and a of the deletions are one-edge classes, then either a≤1 or the patching lemma gives a≤4. Using the exact minimum after deletion and inducting the second minimum from n=6 gives
```
W ≥ a(n−3)+(n−a)2(n−4) = 2n(n−4)−a(n−5).
```
At a≤4 this is strictly larger than 2(n−3)². This proves the second minimum and its equality classification for n≥7. The finite n=6 basis check is below.

For the third minimum take n≥8. If no deletion is trivial and a≤2, the same lower bound is at least 2(n−2)(n−3)−2, two above the claimed third weight. If a≥3, the patching classification gives two disjoint edges or a triangle. Two disjoint edges appear simultaneously in exactly two unoriented four-cycles, so their sum in the binary code has weight 2(n−2)(n−3)−4. A triangle of flipped edges has weight 3(n−4)(n−3): each adjacent pair shares n−3 four-cycles and no four-cycle contains all three triangle edges. This is strictly above the claimed third weight for n≥8. The same comparison works in the star case s≥3, completing classification.

## Exact base check on six vertices

Gauge the root star of K₆ positive and fix one leaf-edge sign using reversal followed by a root switch. This leaves 512 masks. The first two positive weights are 12 and 18, of frequencies 15 and 70 in the labeled quotient. Reproduction:
```js
const n=6, id={}, C=[];
let M=0;
for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)id[[i,j]]=1<<M++;
const bit=(a,b)=>id[[Math.min(a,b),Math.max(a,b)]]??0;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)
for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
 for(const x of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])
  C.push(x.reduce((y,z,i)=>y^bit(z,x[(i+1)%4]),0));
const hist=new Map();
for(let u=0;u<(1<<(M-1));u++){
 let w=0;
 for(const c of C){let x=u&c,k=0;while(x){x&=x-1;k^=1;}w+=k;}
 hist.set(w,(hist.get(w)??0)+1);
}
const h=[...hist].sort((a,b)=>a[0]-b[0]).slice(0,3);
if(JSON.stringify(h)!=="[[0,1],[12,15],[18,70]]")throw Error("base");
```

## Historical cues and scope

- [June unit-distance deletion ladder](https://github.com/eliottcassidy2000/math/blob/b9be49c9c3625d8a4faf7c3d1fe311cf08b732b7/01-canon/theorems/THM-461-unit-distance-deletion-ladder-and-floor.md) uses exact multiplicity on deletion cards. Here the weight on a card also has a low-defect type, and overlapping cards force a common gauge.
- [August even-graph triangle quotient](https://github.com/eliottcassidy2000/math/blob/e3857ec8eccd142d69ce9a94904c9adf24025fcd/01-canon/theorems/THM-4078-even-graph-triangle-quotient-spectrum-and-boolean-noncommutation.md) distinguishes weighted cycle operators from Boolean adjacency. This result concerns the individual four-cycle Hamming word, not Boolean quotient spectra.
- [November weighted birth cuts](https://github.com/eliottcassidy2000/math/blob/7578ae89ff46c92a082840e0880582b6930898e2/05-knowledge/results/session192_surprising_approaches_20261105/weighted_cuts/PROOF.md) shows why star information lives on a cut. The unweighted star product s(n−1−s) here is a different exact observable; no Hamiltonian-path distribution is transferred.
