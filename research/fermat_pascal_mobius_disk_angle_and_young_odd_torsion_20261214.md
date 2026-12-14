# The inner Pascal disk is a transpose sum after Möbius cancellation

This extends the [first circular contact](https://github.com/eliottcassidy2000/math/blob/3f0270fc57330d2ddc7f07fdb79b56c78fa0b05d/research/fermat_gilbreath_pascal_disk_inner_contact_schur_20261214.md) and the [24q Smith table](https://github.com/eliottcassidy2000/math/blob/cb9ecbf6b516c130bba99be939cfee0d99dad1b2/research/gilbreath_inner_disk_four_torsion_wall_and_dyadic_pell_20261214.md) in a different way: an exact, entrywise normal form for a growing-width layer. A Young replacement in that same form gives arbitrarily much odd torsion; it is not a circular example.

## Open disk

Let q≥8 be dyadic, p=2q, D=R²−5q², and T=floor(sqrt(2q)). Assume 0<D≤2qT. Use the binary no-carry board cut by x²+y²<R² with both axes ranging over nonnegative integers <R. Keep the high indices as offsets from p; zero-pad the compressed presentation when needed. Define the T×T matrix

    E[j,k] = [j&k=0 and (4k+2j)q+k²+j²<D].

Up to the p unit factors from the core, zero-padding, and an inessential overall sign, the Smith presentation is exactly **E+Eᵀ**. In particular, the growing band uses a matrix of side at most floor(sqrt(2q)) rather than the full disk diameter. If D is much smaller, use side ceil(D/(2q)) instead.

Proof. Let B_p be the uncut no-carry matrix; its inverse K_p is the tensor power of [[0,1],[1,−1]]. The low-low B_p is uncut since disjoint indices below p have sum at most p−1; the high-high block vanishes since R<2p. Integral elimination leaves CᵀK_p C (up to sign), with C the low versus high rectangle. Split C=(C₀;C₁) by y<q or y≥q. The inverse decomposes as [[0,K_q],[K_q,−K_q]]. The upper part C₁ is E padded and its rows j are <T≤q/2; two such j do not have OR q−1. Hence C₁ᵀK_q C₁=0.

The term at y=q−1−u in K_q applied to the j-th upper row is nonzero exactly for u a submask of j, with sign (−1)^(popcount(j)−popcount(u)). A low offset l can pair with it exactly when l is a submask of u and the point (p+l,q−1−u) lies in the disk. Whenever C₁[j,k]=1, **all** these low partners lie in the disk: first maximize at l=u, then increase u to j. The resulting squared norm (p+j)²+(q−1−j)² minus p²+(q+j)² is (j+1)²−2q≤0. The latter point lies in the disk because (p+k,q+j) does. This comparison also proves that any partner used is in the actual, unpadded index set. The signed sum over l⊆u⊆j is 1 if l=j and 0 otherwise. Therefore C₀ᵀK_q C₁=E exactly. Add the transposed term.

The essential transferable condition is that every marked high entry has its full lower submask interval available. No statistical claim on the primes is needed or obtained.

## A Young replacement has unbounded odd torsion

Fix any dyadic h≥1, take q≥8h dyadic and p=2q. Use a board of side p+3h. Keep B_p uncut and the high-high block zero. Take C₀ to be the full no-carry rectangle. In the upper part permit coordinate Young column heights (3h repeated h times, 3h repeated h times, h repeated h times), then apply the no-carry test. Reflect the cut in the transpose. This is a coordinate lower-ideal mask before the no-carry test. The high rows are supported on j<3h, so their pairwise OR cannot reach q−1. Full C₀ gives the same Möbius identity. The upper shape is a dyadic blow-up, and disjointness separates into the coarse bits and the last log₂(h) bits:
    
    E = [[1,1,1],[1,0,0],[1,1,0]] ⊗ B_h
    E+Eᵀ = [[2,2,2],[2,0,1],[2,1,0]] ⊗ B_h.

The 3×3 factor has an entry 1, a minor −1, and determinant 6. Since B_h is unimodular, the additional Smith factors are 2h ones and h sixes. Thus the added 3-primary group is (Z/3)^h at every dyadic scale. This is an exact geometric separation: a binary no-carry triangle does not limit the *integer* torsion to 2-primary; the overlapping Young mark matters. It is separate from the arithmetic Sierpiński cover and from a uniform Gilbreath wall-height certificate.

## Replay

Direct integer multiplication against the tensor inverse checks the transpose-sum representation at 97 circular cutoffs and five Young blow-ups. The proof above gives the infinite statement.

```js
function direct(q,D,h=0){
 const p=2*q,r=h?3*h:Math.ceil(D/(4*q)),n=h?r:Math.ceil(D/(2*q)),N=Math.max(r,n);
 const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
 const E=Array.from({length:N},(_,j)=>Array.from({length:N},(_,k)=>
  j<q&&!(j&k)&&(h?k<r&&j<([3,3,1][Math.floor(k/h)]??0)*h:
    (4*k+2*j)*q+k*k+j*j<D)?1:0));
 const A=Array.from({length:N},(_,k)=>Array.from({length:p},(_,y)=>k>= (h?r:Math.ceil(D/(2*q)))?0:
  h?(y<q?+(!(k&y)):(E[y-q]?.[k]??0)):+(!(k&y)&&((p+k)**2+y*y<5*q*q+D))));
 const S=Array.from({length:N},()=>new Int32Array(N)),b=Math.log2(p);
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((x|y)===p-1){
  const s=(pc(x)+pc(y)+b)%2?-1:1;
  for(let i=0;i<N;i++)if(A[i][x])for(let j=0;j<N;j++)if(A[j][y])S[i][j]+=s;
 }
 if(S.some((row,i)=>row.some((v,j)=>v!==E[i][j]+E[j][i])))throw Error([q,D,h]);
}
let checks=0;
for(const q of [8,16,32,64,128]){
 const T=Math.floor(Math.sqrt(2*q)),cc=new Set([1,2*q*T]);
 for(let j=0;j<T;j++)for(let k=0;k<T;k++){
  const D=(4*k+2*j)*q+k*k+j*j+1;
  if(!(j&k)&&D<=2*q*T)cc.add(D);
 }
 for(const D of cc){direct(q,D);checks++;}
}
for(const h of [1,2,4,8,16]){direct(8*h,0,h);checks++;}
console.log(checks);
```
