# The integral Smith census for every polar direction deletion pattern

For each affine Brouwer–Haemers factor retain **any** subset of its ten isotropic directions, with no lower bound on its size. The integer triangle matrix of the categorical tensor has no Smith valuations other than 1 at the prime 3. Here is the full description, extending the [five-deletion result](https://github.com/eliottcassidy2000/math/blob/41f2182c85816fb6f47b4b03c58313a2b7126a43/research/polar_tensor_five_deleted_directions_sharp_peeling_and_smith.md). We count one Smith position per vertex column, declaring a vanishing one zero.

If one factor retains no directions, the entire tensor has no edges and all Smith columns are zero. Otherwise write d_i for the dimension of the span of the retained directions in F3^4. There are B=3^(Σ_i(4−d_i)) identical connected components, each on N=3^(Σ_i d_i) vertices. Assign each connected factor component the pair (free,three) from this table:

| Retained directions | Case | (free, three) |
|---:|---|:---:|
| 10 | Full | (0,6) |
| 9 | — | (2,4) |
| 8 | — | (4,3) |
| 7 | — | (6,2) |
| 6 | deleted quartet spans | (8,1) |
| 6 | deleted quartet coplanar | (10,0) |
| 5 | removed set contains no coplanar quartet | (10,1) |
| 5 | removed set contains a coplanar quartet | (12,0) |
| 4 | retained quartet spans | (16,0) |
| 4 | retained quartet coplanar | (6,0) |
| 3, 2, or 1 | — | (2^d_i,0) |

If every factor is full, there is one component, with zero free columns and 5k+1 entries equal to 3. In every other nonempty case, **each** component has free count equal to the sum of the free column counts and three-count equal to the sum of the three-counts **minus the number of full factors**. The remaining columns are units. Multiply each total by B for the entire tensor.

## The small retained direction systems

Every component is a coset of the span of the retained directions because differences from those directions generate exactly that span. Any three distinct directions are independent: a line joining distinct isotropic points of this elliptic quadric contains no third isotropic point. Thus ≤3 directions give a Hamming graph H(d,3) on a component, with only coordinate-line triangles. A spanning quartet gives H(4,3). Over an arbitrary ring, the coordinate line-sum equations are freely determined by the 2^d values on the binary subcube, using the two one-dimensional free basis words (1,0,−1),(0,1,−1) and their products. This gives no torsion.

A coplanar quartet gives three independent directions and one diagonal after rescaling basis vectors, i.e. the 27-site line system with directions 100,010,001,111. Away from characteristic 3, Fourier frequencies nonzero on the three basis directions are triples of ±1. The diagonal removes the two constant-sign triples, leaving six free modes. This accounts for all non-3 characteristics and the rationals. Over F3 the following direct small-rank check already gives rank 21, the full rational rank. So this case too has no torsion.

```js
const mod=x=>((x%3)+3)%3;
const V=Array.from({length:27},(_,i)=>[1,3,9].map(t=>Math.floor(i/t)%3));
const directions=[[1,0,0],[0,1,0],[0,0,1],[1,1,1]];
const A=[];
for(const v of V)for(const d of directions){
 const R=[0,1,2].map(t=>v.reduce((s,x,j)=>s+mod(x+t*d[j])*3**j,0));
 if(R[0]!==Math.min(...R))continue;
 const row=new Uint8Array(27);R.forEach(z=>row[z]=1);A.push(row);
}
let k=0;
for(let j=0;j<27;j++){
 const z=A.findIndex((x,i)=>i>=k&&x[j]);if(z<0)continue;
 [A[z],A[k]]=[A[k],A[z]];const u=A[k][j];
 for(let l=0;l<27;l++)A[k][l]=mod(u*A[k][l]);
 for(let i=k+1;i<A.length;i++)if(A[i][j]){const f=A[i][j];for(let l=0;l<27;l++)A[i][l]=mod(A[i][l]-f*A[k][l]);}
 k++;
}
if(k!==21)throw Error(k);
```

## Every nonfull component supplies an integral charge unit

For a proper deletion at ≥5 retained directions, use the tangent functional to a deleted direction: it is nonzero on every retained direction. In a Hamming component take the sum of the coordinates, and in the four-direction planar component use the functional (1,1,2). In each case a fiber indicator of a nonzero level is zero at the basepoint and has line-sum exactly one on every retained line, over the integers. A difference of two level indicators is a homogeneous null word whose basepoint value can be one, so normalization reduces the free dimension by one without losing torsion.

Since all the nontrivial local components are connected and have triangles, each categorical component is connected (use sufficiently long walks of either parity in all factors). Any triangle in it is a product of affine-line triangles with an ordering in each factor, so the [rectangle decomposition](https://github.com/eliottcassidy2000/math/blob/a653d7adf4944f61d4336ae896cc3727d258957e/research/ramanujan_polar_tensor_triangle_integral_smith_exponent_three_20261214.md) applies in each component over Z/ell^a. One needs one global constant and one normalized constant-charge function per factor. At 3, each full factor has normalized torsion count five and no charge freedom. Each nonfull factor has its normalized local choice plus one free charge; thus the extra charge offsets the free normalization. One of these charge variables makes the single equation a unit pivot, canceling the global constant. Away from 3, full factors have only the normalized zero choice; one can absorb their common scalar contribution in the same unit pivot supplied by a nonfull factor. This proves the componentwise formula, including mixed disconnected factors.

For peeling, the table gives an all-pattern lower bound over F3. Sharpness through five deletions was proved separately; the Smith computation alone does not identify a peeling witness in the remaining patterns. None of these statements settles unrestricted Erdős #600.
