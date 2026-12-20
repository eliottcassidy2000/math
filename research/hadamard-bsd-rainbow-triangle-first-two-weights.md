# The first non-line word in the rainbow triangle code

In [Euler's rainbow triangle bank](https://github.com/eliottcassidy2000/math/blob/0db9e0f59e231527c71a8ef7bbf9e135ed3e899e/research/euler-bsd-rainbow-triangle-octahedron-distance.md), words have form C(i,j,k)=A(i,j)+B(j,k)+D(k,i) over F₂. A line is the word made by a single cross-edge flip.

If the three shores have minimum size s≥3, every nonzero word of weight below 2s−2 is a line. On n+n+n, there are exactly 3n² minimum words of weight n and precisely 3n³ words of the next nonzero weight 2n−2. The latter are XORs of two intersecting perpendicular lines.

Proof: take slices normal to a shore of size s. Any difference of slices is an additive row/column matrix. On a b×c board such a matrix has weight r(c−t)+(b−r)t, where r,t count selected rows and columns. If either set is trivial, the matrix is a union of parallel lines. Otherwise, complement both sets if necessary to give r≤b/2. Minimizing first in t≥1 then r≥1 shows weight at least b+c−2, with equality on square n×n only when exactly one row and column are selected up to simultaneous complement. Consequently every nonzero difference has weight ≥s.

If any slice is zero, every nonzero slice is additive, and below 2s−2 there is only one nonzero slice, a single row or column. If all slices are nonempty and total weight <2s−2, at least one slice is a singleton. Any slice differing from it has weight at least s−1; with s−1 other nonempty slices this would force weight ≥2s−2. So all slices are the same singleton, again a line.

For n+n+n at equality 2n−2, a zero slice forces exactly one nonzero slice, an XOR of a row and column. If all slices are nonempty, there is still a singleton slice; exactly one slice must differ and it has weight n−1. Its difference from the singleton is an additive matrix of weight n, namely a single row or column containing the singleton. This is again the XOR of intersecting perpendicular lines. The common orthogonal plane, the missing intersection point, and the two directions recover the pair uniquely even for n=3. Choose the intersection (n³ possibilities) and the pair of directions (3 possibilities). Thus the first genuinely joint discrepancy has a sharp threshold and an exact count, unlike a bound just on the minimum distance.

The exact n=3 replay verifies 27 words at weight 3 and 81 at weight 4 among all 524,288 words. This is a finite observation model, not an arithmetic height result.

```js
const n=3,z=[];
for(let j=0;j<n;j++)for(let k=0;k<n;k++){let x=0n;for(let i=0;i<n;i++)x^=1n<<BigInt((i*n+j)*n+k);z.push(x);}
for(let i=1;i<n;i++)for(let k=0;k<n;k++){let x=0n;for(let j=0;j<n;j++)x^=1n<<BigInt((i*n+j)*n+k);z.push(x);}
for(let i=1;i<n;i++)for(let j=1;j<n;j++){let x=0n;for(let k=0;k<n;k++)x^=1n<<BigInt((i*n+j)*n+k);z.push(x);}
let H=Array(n**3+1).fill(0), v=0n;for(let i=0;i<1<<z.length;i++){if(i)v^=z[31-Math.clz32(i&-i)];let w=0;for(let u=v;u;u&=u-1n)w++;H[w]++;}
if(H[1]+H[2]||H[3]!==27||H[4]!==81)throw Error(H);
console.log({rank:z.length,words:1<<z.length,first:H.slice(0,7)});
```
