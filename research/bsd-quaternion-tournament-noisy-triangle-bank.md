# Noisy quaternionic tournament reads: an exact distance and a better gap

[Euler's quaternionic readout](https://github.com/eliottcassidy2000/math/blob/e1fac9ade13e7043cc7721cb405c88109df8477e/research/euler-bsd-quaternion-tournament-triangle-switching.md) reads a triangle sign from a marked principal volume in the finite determinant part of the BSD manuscript. Two finite questions are separate: how far the two real volume values are separated, and how many wrong decoded signs the redundant bank tolerates. Both admit exact controls.

## 1. One or several named roots, with exact arbitrary error tolerance

Take n≥3, a set H of k named roots, and read every triple meeting H. The word of triangle signs encodes the switching class; its **minimum Hamming distance is min(k,n−2)**. Hence t erroneous signs and f erased signs are jointly correctable exactly up to the worst-case criterion
```
2t+f < min(k,n−2).
```
Named tree-edge signs are a separate register for the labeled tournament and are assumed exact here. Corruption of tree marks is not repaired by switching-invariant volumes.

Work with binary triangle differences between two inputs. Each tetrahedron has even sum of its four triangle bits (every edge appears twice). For any triangle with at least two roots, all n−2 candidate reports are present: its own measurement and the (n-3) three-face estimates using one external vertex. These estimates have disjoint supports in the measured words. Thus if such a triangle is nonzero, any nonzero difference has weight at least n−2.

Otherwise fix a root r and gauge its incident edge differences to zero. For every other root h and each u, the edge difference h,u is zero by triangle r,h,u. The only possible nonzero differences are between nonroots. Each such edge gives the same bit in each of k read triangles with one root. This gives the other lower bound k. When at least two nonroots exist, one nonroot edge flip attains weight k; when at most two exist all triangles are read, and any single edge flip has weight n−2. The k=1 case has no two-root triangles and follows from the same rooted gauge.

**Explicit decoder.** First use the n−2 disjoint estimates to decode every triangle with at least two roots, discarding any estimate using an erased sign. For a triangle r,u,v with two nonroots, the k estimates are its own report or the report h,u,v corrected by the two now-known bits r,h,u and r,h,v. Again the uncorrected signs used are distinct. Majority yields all needed rooted signs; normalizing a root star recovers the switching class. At the upper boundary, the ordinary two-codeword overlap of mixed Hamming balls shows worst-case ambiguity. In particular the full triangle bank corrects ⌊(n−3)/2⌋ mistakes. Its minimum nonzero words are exactly the triangle stars of individual edges: pick one nonzero face abc; equality forces exactly one of abv,acv,bcv at each external v and no others. Comparing the tetrahedra using two external vertices forces all such selections to use the same internal edge. For n=3,4 the same statement follows directly from the single triangle or the four-face parity check.

This is the [marked K₄ relation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) used as a decoder rather than a comparison metaphor. It is also the degree-two instance of the named-syndrome viewpoint behind [the old Golay erasure bank](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-golay-19-20.md), though these are different codes.

## 2. Round-robin edge labels improve the elementary volume gap

The Vandermonde test only requires the three parameters on each triangle to be distinct. Therefore one can reuse a parameter on **disjoint** edges: give K_n a proper edge coloring from the usual round-robin construction. For odd n use vertices Z_n and color (i+j)/2; for even n use Z_(n−1) plus ∞, color (i+j)/2 inside the cyclic group and color ∞i by i. There are m=n or n−1 colors respectively. This is the optimal color count for the single-parameter method: degree forces ≥n−1 colors and the matching-size bound for odd n forces ≥n.

Set t_e=color(e)/m and use the labels (1,t_e,t_e²) in the three imaginary axes. Their norm is at most √3. Set η=1/[4(n−1)] in Euler's Hermitian matrix; its off-diagonal maximum absolute row sum is <1, so positive definiteness is uniform. For any triangle the absolute Vandermonde is at least 2/m³, since in sorted order the consecutive grid differences are at least 1/m and the extreme difference at least 2/m. The gap between the two possible centered r-volume values (including the factor r in the signed triple term) is therefore at least
```
4r η³ · 2/m³ ≥ r/(8 n⁶).
```
The diagonal and squared-norm parts are known. Any local volume error smaller than half this gap decodes that sign without error. An arbitrary set of worse measurements is then handled by the separate sign-error budget above. This is an explicit margin, not a claim of optimal conditioning over all quaternionic labels or a statement about the manuscript's arithmetic point extraction.

## Small exact replay

```js
function pc(x){let c=0;for(;x;x&=x-1)c++;return c;}
for(let n=3;n<=7;n++){
 let f={},N=0;for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)f[i+","+j]=1<<(N++);
 const x=(a,b)=>f[a+","+b]||0,R=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)R.push([a,x(a,b)^x(b,c)^x(a,c)]);
 for(let k=1;k<=n;k++){let d=Infinity;for(let u=1;u<1<<N;u++){let w=0;for(const [a,v] of R)if(a<k)w+=pc(u&v)%2;d=Math.min(d,w);}
 if(d!==Math.min(k,n-2))throw Error("distance");
 }
}
for(let n=3;n<=30;n++){
 const q=n%2?n:n-1, inv=(q+1)/2;
 const color=(i,j)=>j===q?i:i===q?j:((i+j)*inv)%q;
 for(let i=0;i<n;i++)if(new Set(Array.from({length:n},(_,j)=>j).filter(j=>j!==i).map(j=>color(i,j))).size!==n-1)throw Error("round robin");
}

```
