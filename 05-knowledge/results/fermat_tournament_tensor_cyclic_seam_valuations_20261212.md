# Integral tensor contraction on marked tournament tilings with a cyclic return

**Status:** a finite, proved matrix–tournament dictionary and a candidate local test for an eventual shtuka comparison. No construction of the absolute shtuka, new matrix-multiplication exponent, or verification of the source manuscripts is claimed.

## Carrier and exact contraction

Use the [off-diagonal square tiling chart](fermat_tournament_matrix_seam_frobenius_read_20261212.md): disjoint ordered vertex banks of size m=n−1, fixed tournaments inside the banks, and frozen matching arcs. Each remaining crossing is its own binary matrix entry; the reverse bank is J−Uᵗ, not an independent variable. A literal single two-tip amalgamation has one free edge and is not the whole matrix cube. On three banks the matrix product is a directed two-step path count with a specified middle bank; on more banks it is the analogous tensor contraction.

Now demand a common **marked cyclic return** F permuting each bank and preserving the cross charts. Ordinary tournament examples can use odd orbit lengths, orienting each orbit by a cyclic tournament and orientations between whole distinct orbits uniformly unless a cross chart prescribes them. The linear formula itself works for all periods. Select one F-orbit from each of k+1 successive banks, with lengths n₀,…,n_k. Use marked origins and index each orbit by its forward F-exponents. The i-th block is
```
U_i(x,y) = u_i(y−x mod d_i),   d_i = gcd(n_(i−1),n_i).
```
Indeed common translation on the two indexed cycles has orbits classified by the relative exponent modulo their gcd. Put g=gcd(n₀,…,n_k), and write `bar(u_i)` for the sums of u_i over each residue modulo g. The contribution of this orbit path to the matrix product at endpoints (x,z) is
```
W · (bar(u_1) * ... * bar(u_k))(z−x mod g),
W = g · product(n_i for 0<i<k) / product(d_i for 1≤i≤k),
```
where * is cyclic convolution on g residues. Sum over all internal orbit choices for the full block. The formula uses only integer sums and products, so it works over any commutative coefficient ring (and counts repeated contributions in a commutative semiring).

**Proof.** For fixed projected differences r_i mod d_i, representatives of intermediate coordinates are possible exactly when the sum of r_i agrees with z−x mod g. On integers, adjust the increments by independent multiples of d_i so that they sum to the actual endpoint difference; this is possible exactly by Bézout. Reducing each intermediate coordinate modulo n_i does not change any edge difference. The map from the intermediate cyclic coordinate product to the difference tuple is affine with constant-size nonempty fibers, since it is a translate of a group homomorphism. There are product(d_i)/g compatible tuples and product(n_i for 0<i<k) inputs, giving exactly W per tuple. Grouping by r_i mod g gives the stated convolution.

## The arithmetic content of a path has a run formula

For a prime p let a_i=v_p(n_i). At height h≥1 mark the sites of the path with a_i≥h. Then v_p(W) is the sum over h of the number of contiguous marked runs meeting **neither** endpoint. Indeed the valuation expression is the sum of the internal heights, minus the sum of the minima across neighboring heights, plus the minimum height of the full path. At each level a run of length L contributes L minus its occupied endpoints to the first count and L−1 to the second. The full-path minimum cancels the −1 left only by a run meeting both endpoints.

So a path with h internal runs counted across levels is invisible modulo p^h regardless of the symbols. The bound is sharp for individual unrestricted orbit blocks: take delta symbols so the convolved coefficient is 1. The polynomial tensor entries for an individual projected mode literally have W as their integer content, since every admissible monomial has coefficient W. With binary charts fixed zero positions can remove some monomials, but cannot introduce a lower valuation. E.g. 3-primary lengths (1,9,3,9,1) give one internal run at level one and two at level two, for W=27. Counting only the highest intermediate depth would miss one digit. For k=2 the formula reduces to
```
v_p(W) = max(0, a_middle − max(a_left, a_right)).
```
For fixed endpoints and a p-power middle action, the mod-p formula keeps only fixed seam vertices. The higher-level rule is an integral refinement of that fixed-point calculation. The scalar identity log W = sum_p v_p(W) log p is just the usual product formula in this finite model, not an adelic theorem for arbitrary tensors.

## Why independently unmarking both tilings loses the product

Rotating the origin on both sides of an internal seam changes the two adjacent symbols by opposite translations. After projection to g the translations cancel. Rotating on just one side instead shifts that path's convolution. For one orbit path this shift may be absorbed into an outer rotation when allowed; for a sum of parallel paths their **relative** phases cannot in general be absorbed. Thus neither an orbit count nor the independent isomorphism classes of the two tilings are a general composition law.

Here is a completely binary, zero-diagonal 6-by-6 witness. Each bank has two triples rotated by F. Use only the first outer triple on each side. The first block connects each active left vertex to index i+1 in **both** middle triples. The second block connects each middle triple to index i+1 in the active right triple. Thus each active row has a single supported entry with value 2 at offset +2. Relabel only the second middle triple in the right tiling, giving its connection offset 0 instead of +1. This is the same right tiling as a bank-colored tournament up to a rotation preserving its internal 3-cycles. The left tiling is unchanged, the two cross charts still have zero diagonals, but each active output row now has two entries 1, at offsets +2 and +1. Even forgetting all outer names the output entry multisets differ; the Boolean products differ as well. Reduction modulo 2 turns the aligned product into zero and leaves the misaligned one nonzero. This does not use a label lost from a single amalgamation as if it were a full free matrix.

## Exact cyclic phase lattice, and the first genuinely semilinear test

**Cyclic forgetting.** Fix one outer orbit pair and let G be the gcd of its two periods. View its difference symbol in R=Z[t]/(t^G−1). For a two-step gluing, assume the independent rotations of the middle orbits are all allowed, for example inter-orbit seam orientations are uniform. Write F_j for the contribution of middle orbit j with zero phase, including W and repeated coefficients when its own period g divides G. A rotation multiplies F_j by a power of t. All phase-change differences generate exactly
```
L = (t−1)(F_1,...,F_s) inside R.
```
The adjacent phase changes generate the right side, and every difference of two translates telescopes into adjacent changes. This is the cyclic counterpart to [Euler's unrestricted permutation contrast lattice](https://github.com/eliottcassidy2000/abstract-structures/commit/6c67f245fa92d5800dbefda9915bfbd22cef199d), not the same symmetry group. Multiplication by (t−1) identifies Z[t]/(1+t+...+t^(G−1)) with the augmentation-zero lattice of R. Consequently the quotient of that lattice by L is literally
```
Z[t]/(1+t+...+t^(G−1), F_1,...,F_s).
```
Over a field its dimension is the degree of the gcd of these polynomials, including in characteristic dividing G, where characters alone miss multiplicities. With a single F coprime to 1+t+...+t^(G−1) over Q, the index is the absolute resultant. These assertions compare **the lattice generated** by phase changes, not the assertion that each lattice point is a single possible product.

**Semilinear test.** Over a coefficient ring with automorphism σ, replace simultaneous invariance by U_i(Fx,Fy)=σ(U_i(x,y)). Fix the endpoint vertices and let M=lcm(n₀,n_k), N=lcm(n₀,…,n_k). The simultaneous shift F^M fixes both endpoints and permutes every admissible set of intermediate coordinates for a fixed tuple of differences. Each orbit has length N/M: it closes exactly when the shift is zero in every orbit. Its contribution for one weight z is the trace sum
```
z + σ^M(z) + ... + σ^(N−M)(z)
```
rather than (N/M)z in general. Here σ^N fixes z, since each factor returns after F^N. This is an exact replacement term, not a claim that the symbols remain integer convolution after semilinear transport.

In particular, take fixed endpoints, a middle 3-cycle, and the integers of the unramified cubic extension of Q₃ with arithmetic Frobenius σ. Modulo 3 write F₂₇=F₃[x]/(x³−x−1). Frobenius cycles x,x+1,x+2, and the residue-field trace of 2x² is 1 (the three squares sum to 2). Choose any lift w of 2x². Set the left coefficients to σ^j(w) and the right coefficients all to 1. The resulting product is 1 mod 3, whereas every Frobenius-*invariant* integer block on the same orbit path gives a multiple of 3. This is a coefficient lift, not an ordinary binary arc labeling: the binary coefficients live in the σ-fixed ring. It identifies the first place where a putative shtuka comparison has to transport a trace operator rather than reuse the integer orbit weight.

## Source method and absolute-shtuka boundary

- In the linked [matrix multiplication manuscript, Introduction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex), the multiplication tensor matches *the same* middle index j in e_(ij)⊗e_(jk)⊗e_(ki). For their formal circuit statement, the variables are algebraically independent and equality must hold as a polynomial/rational-function identity even over finite fields. A binary tournament specialization does not certify that general identity or bound its rank.
- The linked [Euclidean tensor geometry, Introduction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex) explicitly distinguishes one shared label across three sites from three independent pairwise wires. In the paper their prices are half the perimeter and the perimeter respectively. That shared-index rule motivates retaining the same seam return rather than matching independently unmarked tiles. Our integer weight counts internal lifts, not a Euclidean price, and does not identify the two invariants.
- The linked [adelic comparison manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex) compares local tensor measurement gaps with global height and uses a common choice of embeddings for simultaneous tests. Here W and its prime valuations have an exact common integral model, and the same relative phases must be used in all tests. The multiplication law is for a cyclic permutation return on finite free modules, not a semilinear Frobenius on an analytic chart. A next test is to build a marked contraction on an actual Habiro chart and prove that the finite orbit symbols are compatible under refinement and simultaneous different-prime returns before attempting to descend the tensor. Neither the existence of that comparison nor uniqueness is proved here.

## Exact replay

1,440 paths, 61,561 endpoint matrix entries and 5,760 prime/run checks, along with the diagonal-frozen binary counterexample.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pval=(n,p)=>{let j=0;while(n%p===0){n/=p;j++;}return j;};
const mod=(a,m)=>(a%m+m)%m;
let seed=812;const rnd=m=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%m;
const mul=(A,B)=>A.map(a=>B[0].map((_,i)=>a.reduce((s,x,j)=>s+x*B[j][i],0)));
let paths=0,cells=0,levels=0;
for(const k of [2,3,4,5])for(let t=0;t<360;t++){
 const palette=[1,2,3,4,5,6,8,9,12,15],n=Array.from({length:k+1},()=>palette[rnd(palette.length)]);
 const d=n.slice(1).map((m,i)=>gcd(n[i],m)),g=n.reduce(gcd);
 const w=n.slice(1,-1).reduce((a,b)=>a*b,1)*g/d.reduce((a,b)=>a*b,1);
 if(!Number.isInteger(w)||w<1)throw Error("weight");
 const symbols=d.map(s=>Array.from({length:s},()=>rnd(4)-1));
 const blocks=symbols.map((u,i)=>Array.from({length:n[i]},(_,x)=>Array.from({length:n[i+1]},(_,y)=>u[mod(y-x,u.length)])));
 const con=(a,b)=>a.map((_,i)=>a.reduce((s,x,j)=>s+x*b[mod(i-j,g)],0));
 const projected=symbols.map(u=>u.reduce((a,x,i)=>(a[i%g]+=x,a),Array(g).fill(0)));
 const f=projected.reduce(con),T=blocks.reduce(mul);
 for(let i=0;i<n[0];i++)for(let j=0;j<n[k];j++){cells++;if(T[i][j]!==w*f[mod(j-i,g)])throw Error("product");}
 for(const p of [2,3,5,7]){
  const a=n.map(m=>pval(m,p));let runs=0;
  for(let h=1;h<=Math.max(...a);h++)for(let i=1;i<k;i++)if(a[i]>=h&&a[i-1]<h){
   let j=i;while(j<k&&a[j+1]>=h)j++;if(j<k)runs++;
  }
  levels++;if(runs!==pval(w,p))throw Error("run weight");
 }
 paths++;
}
const zeros=()=>Array.from({length:6},()=>Array(6).fill(0));
const U=zeros(),V=zeros(),W=zeros();
for(let i=0;i<3;i++){U[i][(i+1)%3]=U[i][3+(i+1)%3]=1;V[i][(i+1)%3]=V[3+i][(i+1)%3]=1;W[i][(i+1)%3]=W[3+i][i]=1;}
if([U,V,W].some(M=>M.some((r,i)=>r[i])))throw Error("frozen diagonal");
const before=mul(U,V),after=mul(U,W);
if(before.flat().filter(x=>x===2).length!==3||after.flat().filter(x=>x===1).length!==6)throw Error("phase");
console.log({paths,cells,levels});

```
