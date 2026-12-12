# Rank-two doubly regular tournament trades are signed tripartite

This sharpens the [flat-word local four-port distance bound](https://github.com/eliottcassidy2000/math/commit/899a7f0ec25275b8d7bde37fb47d63efd394a1d9) using structure of the old boards themselves. It does not give linear probe distance for arbitrary nonflat pairs.

Let S,S' be distinct doubly regular skew-sign tournaments on n labels. Set Z=(S−S')/2 and let k be their number of changed unordered arcs. Then:

1. **Rank two forces exactly k=n.** Its changed graph, ignoring untouched vertices, is complete tripartite with positive odd part sizes a,b,c satisfying ab+bc+ca=n. Its orientations are determinants of signed vectors in three plane directions. In particular it touches at least √(3n) ports.
2. Any such **balanced ternary rank-two pattern** supported with the original signs of S, using exactly n arcs, can be reversed and gives another doubly regular tournament. This is not a claim that every size triple embeds in every core.
3. For n≥7, **all distinct doubly regular boards differ on at least (n+5)/2 arcs**. At a flat word in the marked four-port reference bank this is also a lower bound on changed probes. At order seven it is sharp even for raw source arcs.
4. If k<n, the rank of S−S' is divisible by four. Thus the two-direction transfer, despite being the smallest nonzero skew rank, cannot explain the smallest trades in general.

## Rank, signs, and reversibility

On the centered old space, J=S/√n and K=S'/√n are orthogonal complex structures. If J−K has rank two, its kernel is invariant under both: Jv=Kv implies J(Jv)=K(Jv)=−v. On the orthogonal two-plane the structures must be opposite. Thus Z has singular value √n twice. As a ternary skew matrix it has squared Frobenius norm 2k, so k=n.

Choose a nonzero arc Z_ab=1 (rename if necessary). By rank two,
```
Z_ij = det((Z_ai,Z_bi),(Z_aj,Z_bj)).
```
The nonzero vectors lie on the two axes and two diagonal directions of the square {−1,0,1}². Both axes occur owing to the chosen arc. Both diagonal directions cannot occur: their determinant would have magnitude 2. Different occupied directions give every crossing edge, and equal directions give none. Balance Z1=0 is equivalent to zero sum of these vectors, since the vectors span the plane. With two directions each group would have even size and k would be even, contrary to k=n. With three directions the zero-sum equations make the signed counts in the three groups equal up to sign, so their sizes have the same parity. Since k is odd they are all odd. Finally (a+b+c)²≥3(ab+bc+ca) proves the port bound.

Conversely let such a balanced rank-two Z have n ternary arcs matching S. Its two singular values are √n. The inner product 〈S,Z〉_F=2n reaches the value √n||Z||_*=2n. In an oriented orthonormal basis u,v of its plane this means u^T S v=√n. The old structure has operator norm √n, so it maps v to √n u and u to −√n v. Reversing those arc signs sends S to S−2Z, changing only the sign of the structure on that plane, preserving its square and row sums. The result is doubly regular.

A geometric example goes beyond swapping two vertex names. In Paley(27), use F₃[ρ] with ρ³−ρ=1 and the 9 ports F₃+ρF₃, grouped by the coefficient of ρ. Its three classes of size 3 form a cyclic complete tripartite orientation: ρ+F₃ consists of squares while −ρ+F₃ consists of nonsquares. This follows by squaring the 26 nonzero elements, or by noting respectively that ρ,ρ+1,ρ+2 have square roots encoded by 14,10,17 in base 3 coefficient order (constant, ρ, ρ²). Reversing the 27 crossing arcs is a rank-two trade on 9 ports. For comparison, a transposition of labels of any doubly regular board always gives a rank-two trade with sizes 1,1,(n−1)/2: it changes n arcs, and its difference has rank at most two by the rank-one difference of the permutation from identity.

## A uniform source-arc floor

Write U for the u touched labels and d_i for the positive degree of the changed graph at i. Balance makes every d_i even, so k≥u. Take the i-th column z_i of Z. It sums to zero, and S z_i vanishes outside U: the rows of S and S' outside U agree, and their row Gram matrices agree. Also ||S z_i||²=n d_i. On each of the d_i labels in the support of z_i, the zero diagonal of S bounds the corresponding sum by d_i−1 in magnitude; on the other u−d_i labels use d_i. Consequently
```
n d_i ≤ d_i(d_i−1)²+(u−d_i)d_i²,
d_i≥(n−1)/(u−2),  2k≥u(n−1)/(u−2).
```
Combining with k≥u gives k≥(n+3)/2. Equality would force u=k and every d_i=2; here n≡3 mod 4, so u is odd. The changed support would be a union of directed cycles including an odd one.

For a touched cycle vertex i with predecessor a and successor b, z_i=±(e_a−e_b). The column difference S_a−S_b has exactly (n+3)/2 nonzero entries: besides the two entries at a,b, every nonzero has absolute value 2, and its squared norm is 2n. In the equality case its support must therefore be exactly U. If another touched vertex v lay outside the odd cycle then S_(v,a)≠S_(v,b) for every consecutive predecessor/successor pair in that cycle, an impossible alternation around the odd step-two circuit. So U is exactly that odd cycle. But a vertex outside U has S_(v,a)=S_(v,b) for all those pairs, hence attaches uniformly to all U. This is impossible in a regular tournament because |U| exceeds either degree. For n≥7 U would indeed be proper. Thus k≥(n+5)/2.

If the first measured word is flat, its entries have absolute value n+1. Equal total measurement energies give ||M||²≤4(n+1)² d, in unordered coordinates, where M is their difference and d its support size. Tightness gives ||M||²=4(n+1)² k. Thus d≥k≥(n+5)/2 as claimed. If the reference is the first source itself, a rank-two trade commutes with it (the two complex structures agree except for a sign on one invariant plane), so both words are flat and its measured distance is exactly n.

## The four-dimensional mixed piece

The symmetric operator H=−(JK+KJ)/2 commutes with J,K. On its eigenspace at λ, the normalized squared difference is 2(1−λ)I. Its λ=1 sector is unchanged; its λ=−1 sector is the opposite complex structure. Each two dimensions at −1 already contribute n changed arcs by the Frobenius norm formula k=(n/4) tr(I−H).

For −1<λ<1 the operator (K−λ J)/√(1−λ²) is a second orthogonal complex structure anticommuting with J. A unit vector, its two images, and their composite form a perpendicular invariant four-frame. Thus each interior eigenspace has dimension divisible by four. If k<n the opposite sector is absent and the rank of S−S' must be divisible by four. This is the explanatory angle decomposition, not a claim that every four-frame angle can occur on sign boards.

## Exact calibration at order seven

Among all 240 labeled doubly regular seven-boards, all rank-two pairs have source distance seven (2,520 pairs). The minimum source distance is six and occurs in rank four (2,520 pairs). In the replay modular elimination gives rational rank exactly: the matrices are ternary, rank at most six, and every nonzero minor has absolute value at most 6^3<1009 by Hadamard, so no nonzero maximal minor vanishes modulo 1009.

```js
const n=7,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;},B=[],rows=Array(n);
for(let m=0;m<2**E.length;m++){
 rows.fill(0);
 for(let z=0;z<E.length;z++){const [i,j]=E[z];if(m>>z&1)rows[i]|=1<<j;else rows[j]|=1<<i;}
 if(rows.every(r=>pop(r)===3)&&E.every(([i,j])=>pop(rows[i]&rows[j])===1))B.push(m);
}
const p=1009, mod=x=>(x%p+p)%p;
const inv=Array.from({length:p},(_,i)=>i===0?0:Array.from({length:p-1},(_,j)=>j+1).find(j=>i*j%p===1));
function rank(x,y){
 const A=Array.from({length:n},()=>Array(n).fill(0));E.forEach(([i,j],a)=>{A[i][j]=mod((x>>a&1)-(y>>a&1));A[j][i]=mod(-A[i][j]);});
 let r=0;for(let j=0;j<n;j++){const q=A.findIndex((row,i)=>i>=r&&row[j]);if(q<0)continue;[A[q],A[r]]=[A[r],A[q]];
 for(let i=r+1;i<n;i++){const w=mod(A[i][j]*inv[A[r][j]]);for(let k=j;k<n;k++)A[i][k]=mod(A[i][k]-w*A[r][k]);}r++;}
 return r;
}
const hist={};for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){const h=pop(B[i]^B[j]),r=rank(B[i],B[j]);const a=r+':'+h;hist[a]=(hist[a]||0)+1;}
const want={"2:7":2520,"4:6":2520,"4:10":5040,"4:12":4200,"4:14":2520,"6:9":4200,"6:11":5040,"6:15":2520,"6:21":120};
if(B.length!==240||Object.keys(hist).length!==9||Object.entries(want).some(([k,v])=>hist[k]!==v))throw Error(JSON.stringify(hist));
```
