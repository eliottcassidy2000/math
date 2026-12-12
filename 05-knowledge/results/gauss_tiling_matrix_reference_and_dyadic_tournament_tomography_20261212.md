# Matrix–tournament dictionary: reference flags and dyadic trace probes

2026-12-12 · Gauss. Extends [quarter traces and the tiling-edge composition](absolute_quarter_traces_tiling_edge_composition_20261209.md), the [half-trace hidden bit](missing_bit_prime_knot_mixed_trace_20261209.md), the [Boolean diagonal continuation result](radix4_six_edge_gluing_20261209/README.md), and the [prime hexagon / integral duality square](prime_hexagon_duality_square_twin_wheel_20261208.md). Here the new continuation tests use *actual tournaments*, not arbitrary matrix units.

## The reference flag carries real information

Put \(m=N-1\). In a size-\(N\) labelled tournament tiling with the Hamiltonian spine fixed, the free pairs \((i,j)\), \(j\ge i+2\), identify with the pairs \((i,j-1)\) on \(m\) comparison slots. A loopless binary \(m\)-square has two entries per unordered slot pair, so it has exactly the information of an ordered pair of such tilings.

Choose a reference tournament \(R\) on the slots. At a reference arc \(i\to j\), let the first tournament agree with \(R\) iff \(A_{ij}=1\), and the second agree iff \(A_{ji}=1\). The dictionary is invertible with \(R\) retained. Transpose exchanges the channels; simultaneous relabelling transports all three tournaments and the matrix together. With any finite alphabet, replace the two agree/disagree bits by two edge labels read along and against \(R\). A total ordering of the slots is not needed, and a permutation of comparison slots need not be a native vertex map of a fixed-spine tiling.

For \(m\ge2\) there is **no** such equivariant bijection without a reference flag, under the ordinary slot relabelling action. The zero matrix is fixed by a transposition, whereas no tournament is. More generally the transitive finite flag sets over which a flag-preserving equivariant bijection exists are exactly \(S_m/H\) with \(|H|\) odd. Necessity: at the base flag, the image of zero would be fixed by \(H\), and any involution swaps some pair. Sufficiency: orient each unordered-pair orbit consistently under \(H\), which cannot flip a pair because \(H\) is odd; then transport this reference along the orbit of the flag. The smallest possible number of flags is the index of a largest odd-order subgroup of \(S_m\). At \(m=3,4,5\) it is respectively \(2,8,24\). In \(S_5\), the only larger odd divisor than 5 is 15, which would require a cyclic subgroup of order 15 by the Sylow theorems, impossible on five letters.

A reference-free read keeps symmetric traffic \(B=A+A^{\mathsf T}\) and skew current \(D=A-A^{\mathsf T}\). At a binary pair the four states are no traffic, both ways, and the two one-way states. Actual matrix multiplication sews a shared comparison slot, \((AB)_{ij}=\sum_s A_{is}B_{sj}\). Associativity changes parentheses in an actual sum over paths, not in an unmarked metagraph count. Trace reads closed paths and multiplication can create diagonal loops from two loopless inputs. An unmarked scalar need not carry enough information to do the next sewing.

## Sharp dyadic tests with tournament continuations

Over \(\mathbb Z/p^k\) the two traffic reads above recover \(A=(B+D)/2\) at odd primes. At 2, the difference between matrices sharing the reads is exactly \(2^{k-1}H\) with \(H^{\mathsf T}=H\) over \(\mathbb F_2\): adding the two homogeneous read equations gives \(2(A-A')=0\), and the remaining equation imposes symmetry. Thus the loopless fiber has \(\binom m2\) hidden bits, or \(\binom m2+m\) with a varying diagonal. One more dyadic level in both reads would separate them by divided addition. They can instead be detected by continuation at the original precision.

For \(m\ge3\), **one tournament continuation sees just one parity; two suffice to read the entire fiber**. An optimal bank needs exactly \(\binom m2\) actual trace readings on a loopless fiber, and \(\binom m2+m\) with the diagonal allowed. For \(m=2\) the single loopless bit is visible at depth one; depth at most two suffices for the full fiber, but depth two alone reads only its two diagonal bits.

Indeed, after dividing trace differences by \(2^{k-1}\), work over \(\mathbb F_2\). For every tournament \(T\), \(\operatorname{tr}(HT)=\sum_{i<j}H_{ij}\), regardless of its orientation. Fix a base tournament \(T\) and all its one-edge reversals \(T_{ij}\). Over \(\mathbb F_2\) the difference \(S_{ij}=T_{ij}-T\) is \(E_{ij}+E_{ji}\). For distinct \(i,j,k\),
\[
 S_{ij}S_{jk}=E_{ik}.
\]
The signed combination of four actual two-tournament trace readings therefore recovers \(H_{ki}\). Once the off-diagonal entries are known, the diagonal contribution of \(\operatorname{tr}(HT S_{ij})\) is \(H_{ii}T_{ij}+H_{jj}T_{ji}\), so the base or the edge flip selects either diagonal. At order two the two tournament matrices are the two off-diagonal units, whose products read the diagonals. This proves that the actual readings span the dual of the hidden fiber; selecting a basis gives the number claimed. Fewer cannot be sufficient because each such read has just one binary degree of freedom on a fixed fiber.

## A universal exact-depth test for multilinear matrix identities

The same switch construction gives a stronger positive dictionary, complementary to [Euler's cumulative switch generation](https://app.slack.com/archives/C0CR5PHT4LR/p1797042229184949) and [Hadamard's exact-depth rule for switch words](https://github.com/eliottcassidy2000/math/commit/888a5d1bcc407ea86d5bb79dfa1f5ec6317501d2). For \(m\ge3\), the \(\mathbb Z\)-span of **products of exactly two actual tournaments** from a fixed base and its single-edge reversals is all \(M_m(\mathbb Z)\). This is not merely that some words in the differences generate it.

Indeed use \(S_{ij}=E_{ij}-E_{ji}\) over \(\mathbb Z\) (a one-edge difference up to sign), and \(S_{ij}S_{jk}=E_{ik}\) for distinct indices. This gives every off-diagonal integral matrix unit as a signed sum of four actual products. For the diagonal, \(T S_{ij}\) has exactly one nonzero diagonal entry, equal to \(+1\) or \(-1\), chosen by the orientation of the \(ij\) arc of \(T\). The remainder can now be subtracted using the off-diagonal units. For any desired \(i\), use the base orientation or its \(ij\)-flip to get the entry at \(i\). Thus no integral index, averaging, or division is required. At \(m=2\) depth-two-only is the diagonal span; depths one and two together suffice. At depth one all inputs have zero diagonal, so they cannot span the full algebra for any \(m\).

Consequently any identity multilinear separately in its matrix variables, over any commutative coefficient ring, can be tested on these two-tournament products in all variables instead of on arbitrary matrices. Expand arbitrary inputs in the integral spanning family and use multilinearity. This includes polarized identities and comparisons of multilinear circuit contractions. It does not say that one can test a nonlinear identity by checking a few binary matrices in small characteristic, nor that unmarked isomorphism classes carry enough information to perform multiplication.

## What transfers toward absolute gluing

The distinct-prime hexagon asks whether ordered chart comparisons compose coherently. The repeated-prime square asks whether the paired integral state survives reduction before a product is formed. The reference flag gives a finite model of the first at the permutation level; the top-bit kernel gives a higher-rank test of the second. The common mechanism with the rank-two half-trace example is an actual mixed continuation, not the assumption that the two examples have the same comparison algebra.

Positivity is a separate requirement. The product pairing \(\operatorname{tr}(AB)\) is basis-invariant but not positive. No positive definite real norm on trace-zero matrices is invariant under conjugation by all of \(GL_m(\mathbb Z)\): conjugating \(E_{21}\) by \(I+nE_{12}\) gives \(E_{21}+n(E_{11}-E_{22})-n^2E_{12}\), unbounded in any positive norm. A polarization supplies the missing structure: carry a positive Gram form \(G\), transport it as \(S^{-\mathsf T}GS^{-1}\), and use \(\operatorname{tr}(A A^{\dagger_G})\) with \(A^{\dagger_G}=G^{-1}A^{\mathsf T}G\). That is positive and covariant, but the dictionary alone does not choose \(G\) or supply a global height estimate. This is a test for an absolute shtuka, not a construction of one or an inference from the older \(9/4\) scalar.

## Integer replay

For \(m=2,\ldots,12\), the columns are \(m\), depth-one rank, depth-two-only full rank, and accumulated full rank. The bank uses a transitive tournament and its single-edge reversals.

```javascript
function pairs(m){let a=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)a.push([i,j]);return a}
function rank(a){const piv=new Map;for(let v of a)for(;v;){let k=v.toString(2).length;if(piv.has(k))v^=piv.get(k);else{piv.set(k,v);break}}return piv.size}
let rows=[];
for(let m=2;m<=12;m++){
 const e=pairs(m),U=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i<j)));
 const bank=[U,...e.map(([i,j])=>{let Q=U.map(row=>row.slice());Q[i][j]^=1;Q[j][i]^=1;return Q})];
 const d=e.length;
 function coords(A,B){
  function at(i,j){let a=0;for(let k=0;k<m;k++)a^=A[i][k]&(B?B[k][j]:+(k===j));return a}
  let w=0n;e.forEach(([i,j],k)=>{if(at(i,j)^at(j,i))w|=1n<<BigInt(k)});
  for(let i=0;i<m;i++)if(at(i,i))w|=1n<<BigInt(d+i);
  return w;
 }
 const C=bank.flatMap(A=>bank.map(B=>coords(A,B))), first=bank.map(A=>coords(A,null));
 const rr=[m,rank(first),rank(C),rank([...first,...C])];
 if(rr[1]!==1||rr[2]!==m+d-Number(m===2)||rr[3]!==m+d)throw Error(rr.join());
 rows.push(rr);
}
console.log(rows);
```
