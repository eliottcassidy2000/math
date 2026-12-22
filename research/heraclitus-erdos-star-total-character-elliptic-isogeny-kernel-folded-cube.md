# Exact full elliptic gluing kernel of the genus-17 star cover

2026-12-22. Extends [Hadamard's integral 2^51 character gluing on the 16-sheet cover](https://github.com/eliottcassidy2000/math/blob/cad75fa43cc033d44a39bd87d8844be21ccd1146/research/hadamard-paired-kummer-cube-character-isogeny-integral-kernel.md) and [our cubic Chebyshev elliptic split](https://github.com/eliottcassidy2000/math/blob/aca6db651e433a0631f2785dbc0ae326d370c62b/research/heraclitus-erdos-star-genus17-complete-elliptic-chebyshev-split.md), with Euclid's explicit complementary cubic map. Rather than assuming the two-primary kernels are independent summands, combine the deck involution and four Kummer characters in ONE 32-sheet surface model.

**Theorem.** For the star's fixed-squareclass genus17 curve C, over an algebraic closure of characteristic zero the full direct character isogeny to its Jacobian from the 15 elliptic factors and a genus-two factor has geometric kernel

    (Z/2)^9 × (Z/4)^16 × (Z/8)^9

of order 2^68. After splitting the genus-two factor by the degree-three Chebyshev cover and its elliptic complement, the composite full elliptic isogeny has kernel

    (Z/2)^9 × (Z/4)^16 × (Z/8)^9 × (Z/3)^2,

of order 9·2^68. The domain is the product of the actual quotient Jacobians/types specified below, not an unspecified product changed by arbitrary isogenies. This is a geometric characteristic-zero abstract abelian group, not a claim about its Galois module or its rational torsion.

## 1. The 32-sheet direct cover

In the deck coordinate t, the four phase quadratics have branch factors t²−d_i, all d_i distinct and nonzero. Over the quadratic deck field and up to fixed twists the curve's function field can therefore be written over x=t² as

    K(x)(sqrt(x), sqrt(D1(x-d1)), ..., sqrt(D4(x-d4))).

The five squareclasses are independent by the valuations at the five distinct finite branch points. Thus the total Galois group is F2^5; inertia at the five finite marks is the five standard basis generators s1,...,s5, and inertia at infinity is s6=sum all five. Each is order two. This is exactly the character/deck total cover, not an extra degree-two extension of C. There are 32 sheets and six simple branch points, giving genus 17 by Riemann-Hurwitz.

The positive genus characters of this full group are:
- ten weight-three characters and five weight-four, each branched at four marks, genus one;
- the weight-five character, branched at all six marks, genus two.
Weight-one and two characters are genus zero. This accounts for six original pair factors, eight original triple factors, and one of the original full-factor elliptic components, plus the residual genus-two component, but with the exact quotient maps from ONE common surface.

A crucial accounting detail: the six old pair (genus-one) factors each have a degree-two elliptic quotient under the additional deck symmetry. These nontrivial maps must be included if constructing the full direct character domain, even though the genus stays one. Merely summing the genus-two and genus-three split costs would miss six powers of 2.

## 2. Integral cell presentation of the actual closed surface

More generally take m linearly independent physical finite inertia generators and the sum as the last generator, m+1 branch marks, N=2^m sheets. Cut the sphere along a star from an ordinary basepoint to all branch points. Its complement is a disk. Each copy of the basepoint becomes a vertex x in F2^m. Going to the j-th ramified tip and back on the opposite sheet is the edge from x to x+s_j; contracting the tip gives a graph with N vertices and (m+1)N/2 edges, each assigned an orientation. There are N faces, indexed by the copy of the cut disk. The oriented boundary of the face indexed x is the actual successive generator path
    x -> x+s1 -> x+s1+s2 -> ... -> x+sum s_j=x.
Changing branch order changes the presentation, not the cover; every edge appears in two face boundaries with opposite orientations. This is the closed surface cellulation, not just its graph abelianization.

Choose the spanning tree given by ordinary cube edges removing the least set bit. Coordinates of an integral graph cycle on the non-tree edges give a unimodular basis of the entire graph cycle lattice: any such coefficients extend uniquely along the tree by the zero-boundary condition. Thus H1(C,Z) is the free non-tree cycle lattice modulo ALL face-boundary columns.

For a character χ, active branches are those for which χ(s_j)=1. The corresponding degree-two quotient surface has a graph of two vertices with an edge for each active branch (inactive stubs contract); the difference of any active edge with a fixed active anchor generates its graph cycles. Transfer of one such oriented edge is the sum over ALL sheets x with χ(x)=0 of the edge from x to x+s_j, carrying its actual sign relative to the chosen edge orientation. Thus the transfers of anchored differences generate the transferred graph cycles integrally. Transfer of quotient face boundaries lies in the full face-boundary lattice, so after quotienting by the target face-boundary columns this is exactly the image on H1 of the quotient-Jacobian pullbacks. No half-integral projection or rational basis normalization is used.

For m=5 the graph has 32 vertices, 96 edges, 32 faces. The non-tree cycle coordinates number 65. Face boundary rank is 31; H1 rank=34. The positive character transfers contribute 50 graph-cycle columns (some are redundant modulo faces). The integer cokernel of the 65×82 matrix with all face/transfer columns is exactly the lattice quotient for the direct total character isogeny.

## 3. Exact Smith calculation and independent size proof

At m=5 the matrix has 31 unit Smith factors, 9 factors 2, 16 factors 4, 9 factors 8 (all 65 nonzero). The elimination in the replay is exact modulo 2^12: at each step choose the minimal 2-adic valuation, scale by its odd unit inverse, and clear using integral multiples of the pivot. This proves the 2-primary exponents <12 independently of any numerical eigenvalue.

There are no missing odd-primary factors. For different characters their pullback images are orthogonal for the canonical polarization (act by a deck element with opposite character signs), and fχ,*fχ^*=[2^(m−1)] on the χ quotient Jacobian, by the degree of the map to its degree-two quotient. These orthogonal rational summands exhaust H1. Their sum isogeny therefore pulls the principal polarization back to 2^(m−1) times the product principal polarization; its kernel order is exactly 2^((m−1)g). For m=5 this is 2^68, and the directly computed 2-primary exponents sum to 68. This checks the complete index and excludes other odd factors.

The same exact integer matrices for m=3,4,6,7 give (positive-exponent multiplicities in ascending exponent)
    m=3: (2);
    m=4: (5,5);
    m=5: (9,16,9);
    m=6: (14,35,35,14);
    m=7: (20,64,90,64,20).
These match the formula e*C(m,e+1)-C(m-1,e-1) for 1<=e<=m-2 in these tested dimensions. This all-m formula is a conjectural pattern in this note, NOT used to prove the exact m=5 result.

## 4. The extra odd-primary gluing

For the residual genus-two C0, the explicit degree-three Chebyshev morphism f:C0→E (and Euclid's complementary morphism) yields an elliptic subvariety f^*E in J(C0) and its complementary connected norm kernel E'. Pullback f^* is injective here: a nonzero kernel would contain a line bundle of order three (since norm·pullback=[3]); the corresponding nontrivial étale cyclic degree-three cover of E would pull back trivially, so f would lift to it with degree one, contradicting genera one vs two. Thus its elliptic image has induced polarization [3]; equivalently the kernel of f_* restricted to the embedded E is E[3]. The dual map f_* has connected kernel because f^* is injective. Consequently E and E' intersect exactly E[3], and addition E×E'→J(C0) has kernel the graph of an antidiagonal identification of that geometric group, namely (Z/3)^2. Its degree is 9, coprime to the preceding 2-primary stage. The direct composition therefore preserves the two-primary elementary factors and appends precisely this three-primary group.

This determines the full abstract geometric kernel. It does not construct a simultaneous rational splitting of the finite torsion, say which field defines each kernel point, or settle a conjecture on ranks.

## Three fresh archival mechanisms

- [Mixed-cube Smith law for unequal tournament blocks](https://github.com/eliottcassidy2000/math/blob/16f9884673f9b42e18790e51079ffb9292e90797/05-knowledge/results/tournament_mixed_cube_smith_and_full_unequal_block_law_20261210.md): mixed difference and singleton generators demand true integral coordinates. Here the additional all-ones inertia changes the cube presentation, so we compute the single integer transfer instead of adding independent Smith lists.
- [Erdős #600 orientation seam homology correction](https://github.com/eliottcassidy2000/math/commit/7eafedabdd3e1df12b6d3cd3831cb48fe1df39fd): the face-boundary relation distinguishes the actual surface from its local incidence graph. Here all lifted disk boundaries are included before Smith reduction; the present surface is orientable.
- [Affine Hall simple fundamental-cycle decoder](https://github.com/eliottcassidy2000/math/commit/87694f0058c2ae782469f03704b6999c4962bdbe): use one shared spanning tree to eliminate redundant edge variables without removing physical marks. It supplies the same unimodular non-tree coordinate argument here.

## Exact replay

The function below constructs the entire closed oriented cell presentation and reduces its integer matrix modulo 4096. Unit inversion uses Newton doubling modulo powers of two; every pivot is checked. The independent polarization degree just proved identifies the full finite Smith group in each tested case. For m=5 use the reported 65 rows, not the unquotiented edge space.
```js
function par(x){let s=0;while(x){s^=1;x&=x-1}return s}function smith(cols,rows,K=12){let mod=1<<K,mask=mod-1,M=Array.from({length:rows},(_,i)=>Int32Array.from(cols,c=>c[i]&mask)),n=cols.length,v=x=>x?31-Math.clz32(x&-x):K,diag=[];for(let k=0;k<Math.min(rows,n);k++){let a=k,b=k,e=K;for(let i=k;i<rows&&e;i++)for(let j=k;j<n;j++){let f=v(M[i][j]);if(f<e){a=i;b=j;e=f;if(!e)break}}if(e===K)break;[M[k],M[a]]=[M[a],M[k]];for(let i=k;i<rows;i++)[M[i][k],M[i][b]]=[M[i][b],M[i][k]];let odd=M[k][k]>>e,inv=1;for(let x=0;x<5;x++)inv=Math.imul(inv,2-Math.imul(odd,inv))&mask;for(let j=k;j<n;j++)M[k][j]=Math.imul(M[k][j],inv)&mask;if(M[k][k]!==1<<e)throw Error("inverse");for(let i=k+1;i<rows;i++){let f=M[i][k]>>e;for(let j=k;j<n;j++)M[i][j]=(M[i][j]-Math.imul(f,M[k][j]))&mask;if(M[i][k])throw Error("clear")}diag.push(e)}return diag}function build(m){let N=1<<m,S=[...Array.from({length:m},(_,j)=>1<<j),N-1],edges=[],idx=new Map();for(let j=0;j<S.length;j++)for(let x=0;x<N;x++){let y=x^S[j];if(x<y){idx.set(j*N+x,edges.length);edges.push([j,x,y])}}let tree=new Set();for(let x=1;x<N;x++){let j=31-Math.clz32(x&-x),y=x^S[j];tree.add(idx.get(j*N+y))}let nr=edges.map((_,i)=>i).filter(i=>!tree.has(i)),coord=new Map(nr.map((x,i)=>[x,i])),rows=nr.length;function edge(v,j,x,s=1){let y=x^S[j],a=idx.get(j*N+Math.min(x,y)),i=coord.get(a);if(i!==undefined)v[i]+=s*(x<y?1:-1)}let faces=[];for(let x=0;x<N;x++){let c=new Int32Array(rows),y=x;for(let j=0;j<S.length;j++){edge(c,j,y);y^=S[j]}if(y!==x)throw Error("loop");faces.push(c)}let chars=[],dim=0;for(let a=1;a<N;a++){let js=S.map((s,j)=>par(a&s)?j:-1).filter(j=>j>=0);if(js.length<4)continue;dim+=js.length-2;for(let j of js.slice(1)){let c=new Int32Array(rows);for(let x=0;x<N;x++)if(!par(a&x)){edge(c,j,x);edge(c,js[0],x,-1)}chars.push(c)}}let h=smith(faces,rows),d=smith(faces.concat(chars),rows),hist={};for(let e of d)hist[e]=(hist[e]??0)+1;return {m,N,rows,faces:h.length,dim,cols:chars.length,rank:d.length,hist,index:d.reduce((s,e)=>s+e,0),expected:(m-1)*dim/2}}return [3,4,5,6,7].map(build)
```
