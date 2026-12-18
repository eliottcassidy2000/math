# The full integer memory of even square-sum loops

Let G_n have sites 1,...,n, adjacent if their sum is a square. The edge labeled k² acts as the reflection x↦k²−x. On an even closed walk this affine map is the identity, independently of the named walk. Replace k² by the standard basis vector e_k to retain a signed label address: count positive and negative occurrences at alternate positions. The [mod-2 cycle palette](./first-25-square-sum-cycle-palette-and-five-edge-repair.md) forgets signs and includes odd walks. We compute instead the **integral image of even walks**.

If m=floor(sqrt(2n−1)), put
```
K_m = { c in Z^{m−1} : sum c_k = sum k² c_k = 0 }, k=2,...,m.
```
The image is contained in K_m (alternate balance and telescoping vertex coordinates). Exact results:

- For 25≤n≤28 the image is K_7 intersected with the additional relation sum k c_k=0. It is a saturated rank-three lattice.
- For every n≥29 the image is **all** of K_m. In particular the signed root read has image 2Z, despite affine transport remaining the identity.
- A nontrivial loop can still have zero signed label vector: (1,15,21,4,12,24,1) repeats labels (16,36,25) twice.
  
We start walks on sheet 0 at vertex 1. The conclusions for n≥25 also hold for any fixed basepoint on sheet 0 by conjugating a loop by an even path.

## The first-25 basis and the break at 29

Use the parity double cover, whose edges toggle sheet. Orient edges from sheet 0 to sheet 1 and label by e_k. The usual fundamental cycles of a connected cover generate the integral circulation image: traverse to each non-tree edge along the tree and return by the tree. Thus testing that a linear read is exact just asks whether it is an edge gradient. Below are explicit unit basis witnesses, starting with a positive label:
  
    (1,3,6,19,17,8,1)               -> (1,−2,0,2,−1,0)
    (1,3,6,10,15,21,4,12,13,3,1)     -> (0,−1,3,−3,1,0)
    (1,24,12,13,23,2,14,11,25,24,1) -> (0,0,−1,3,−3,1)

These vectors are killed by (1,k,k²), and the minor in coordinates k=2,3,7 is −1. They span the full saturated kernel of those three reads. The extra relation still holds at 28, where one can integrate the edge labels k on the double cover (the replay below checks every edge). At 29 use the walk
```
1 – 15 – 21 – 4 – 5 – 20 – 29 – 7 – 2 – 23 – 13 – 3 – 1 .
```
It gives (−1,−2,2,3,−1,−1), of signed root sum +2. The root sum on K_7 must be even since k²≡k mod 2. Every element of K_7 can therefore subtract an integral multiple of this witness to land in the saturated rank-three kernel already present. This is an integral upgrade of the threshold 29, not another mod-2 observer. The [Mondrian and Bernoulli occurrences of 29](https://github.com/eliottcassidy2000/numerology/commit/cd0ac20b870277887865644d08047acd0bb73bcf) use different carriers.

## Why no relation can return at larger size

G_28 is connected and has an odd cycle (1,3,6,10,15,1). From n≥29 each new site n attaches to the previous graph: the next square strictly above n is less than 2n. So the old graphs and their parity double covers stay connected. When a new label r² first appears, at n=floor(r²/2)+1, there is an old-label edge from n to (r−1)²−n, a previous positive vertex because n<(r−1)²<2n for r≥8. Thus even after omitting the new label, the enlarged cover is connected. Traverse one edge with that new label and close the loop by old edges in the cover; its new coordinate is ±1. Subtracting multiples of that witness from an arbitrary element of K_r kills its last coordinate, leaving an element of K_{r−1}. Induction proves the all-size assertion.

## Gradient replay

```js
function gradient(n) {
  const A=Array.from({length:2*n},()=>[]);
  for(let u=1;u<=n;u++) for(let v=u+1;v<=n;v++){
    const k=Math.sqrt(u+v); if(!Number.isInteger(k))continue;
    for(let p=0;p<2;p++){
      let a=u-1+p*n,b=v-1+(1-p)*n;
      A[a].push([b,k]); A[b].push([a,k]);
    }
  }
  const q=[0], P=Array(2*n).fill(null); P[0]=0;
  let defect=0;
  for(const a of q)for(const [b,k] of A[a]){
    let w=P[a]+(a<n?k:-k);
    if(P[b]===null){P[b]=w;q.push(b);}
    else if(P[b]!==w) defect++;
  }
  return [q.length,defect];
}
const [reached,bad]=gradient(28);
if(reached!==56||bad!==0)throw Error("gradient failed");
if(gradient(29)[1]===0)throw Error("missing first defect");
```

The [full-chord cap](./full-radius-chord-gauss-square-sum-leaves-and-poset-obstruction.md) gives induced cycles with zero signed label vector at large radii, so even the integral observer is not a replacement for named adjacency or directed Hamilton paths.
