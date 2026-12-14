# Deep finite lifts on mixed clocks have an exact kernel count

This is a finite-count counterpart to [mixed-clock augmentation-only witnesses](https://github.com/eliottcassidy2000/math/blob/7c1eb9b4648d7502f34abdb85e92013108673131/research/nemenyi_rule90_mixed_odd_clock_sharp_augmentation_only_digits_20261214.md), [unit Smith prolongation](https://github.com/eliottcassidy2000/math/blob/a0ef009c0f5403db27d7cbfcfcd9e6375c15924c/research/nemenyi_frobenius_unit_lift_prolongation_smith_profile_20261214.md), and [elementary depth counts](https://github.com/eliottcassidy2000/math/blob/cd66fdc3bf47b4a90a86a27cf12da3fd8d7522a2/research/heraclitus_rule90_elementary_clock_all_output_digits_and_census_period.md). For a non-elementary wild clock the underlying map is not zero on the augmentation ideal. Nevertheless a fixed wedge has exact geometric counts, and its starting pattern is an outside-image condition on the integral kernel.

Let O have residue size q and be unramified over Z_p. Put A=O[G] for a wild finite abelian p-group G, B=O[pG], and σ the coefficient Frobenius followed by the p-multiplication map. Let I be the augmentation ideal of A, K=ker(σ|I), and K₀=|G|−|pG| its free rank. For ℓ≥1 let M_ℓ count the classes Z mod p^ℓ in K, nonzero mod p, such that Z^p lies in B+p^ℓA.

For an integral solution U mod p^r of exact coefficient depth d≥1 and augmentation zero, take r=pd+ℓ with 1≤ℓ≤(p−1)d. Then the number of such finite lifts is exactly
```
M_ℓ · q^((p−1)d K₀).
```
In particular, for fixed ℓ advancing the comparison by p digits and the retained depth by one multiplies the count by q^((p−1)K₀). All lifts in this statement have augmentation zero modulo the tested precision; choose augmentation-zero representatives without changing their class. If instead d<r≤pd, the count is (q^K₀−1)q^((r−d−1)K₀). No stabilization beyond the stated wedge is claimed.

## Exact elimination into the integral kernel

Write U=p^d V so σ(V)=t V^p mod p^s with t=p^((p−1)d) and s=r−d. The map σ:I→I_B is surjective and semilinear. Choose a semilinear right section S by picking preimages of the basis elements h−1 for h∈pG, h≠1, and applying inverse coefficient Frobenius. Choose an O-linear projection π:I→I_B which is the identity on I_B, for instance retaining just those h−1 coordinates. Every V decomposes uniquely as Z+S(W), Z∈K. The in-image equation reads
```
W=t π((Z+S(W))^p) mod p^s.
```
The right side is contracting by at least one p-digit because changing W by p^j changes the power by at least p^j, and then multiplication by t gains (p−1)d. Thus for each Z mod p^s it has exactly one fixed point, computed by iteration from zero. In particular the solution is V≡Z mod t. The remaining equation is (1−π)V^p≡0 mod p^ℓ with ℓ=s−v_p(t) if positive. For ℓ≤v_p(t) it is exactly the advertised primitive-kernel condition on Z: outside-coordinate vanishing is equivalent to membership in B+p^ℓ A, and V≡Z mod p^ℓ. It is independent of the sections used for elimination. There are q^((s−ℓ)K₀) choices lifting each valid Z mod p^ℓ, and s−ℓ=(p−1)d. When ℓ≤0 the outside condition is vacuous and one simply counts primitive kernel elements mod p^s.

## The first two gates on actual mixed clocks

M₁=q^K₀−1: in characteristic p the pth power is the very map whose kernel is retained. The second gate already makes mixed clocks visibly different. For any p, the expansion of (Z+pY)^p−Z^p shows divisibility by p², so membership at ℓ=2 depends only on Z mod p. Let W count its successful nonzero residues. Then M₂=q^K₀W. Over F₂ the literal convolution calculation gives
```
G                 K₀    W
C₄                 2    3
C₄×C₂              6    15
C₈×C₂             12    255
C₄×C₄             12    1023
```
Thus C₄×C₂ at r=2d+2, d≥2, has exactly 15·2^(6(d+1)) depth-d lifts, whereas the two order-16 groups in the table have different starting counts even though each later step multiplies by the same factor 2¹². The sampled high-depth reconstruction below checks literal convolution against the retained gate.

This uses [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) to keep the depth and comparison digits separately; [ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) to solve the image equation without forgetting the outside residual; and [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) to compare equal free ranks with different gate counts. The wedge counts neither identify Hamiltonian tournaments nor prove a global descent statement.

```js
function run(n,m){
 const N=n*m,g=Array.from({length:N},(_,i)=>[i%n,i/n|0]),ix=(x,y)=>(y%m)*n+x%n;
 const plus=(i,j)=>ix(g[i][0]+g[j][0],g[i][1]+g[j][1]),dbl=g.map(([x,y])=>ix(2*x,2*y));
 const piv=new Map();for(let i=0;i<N;i++)if(!piv.has(dbl[i]))piv.set(dbl[i],i);
 const free=Array.from({length:N},(_,i)=>i).filter(i=>piv.get(dbl[i])!==i);
 function seed(mask){
  const Z=Array(N).fill(0);
  for(let j=0;j<free.length;j++)if(mask>>j&1){const i=free[j];Z[i]++;Z[piv.get(dbl[i])]--;}
  return Z;
 }
 function square(x){const y=Array(N).fill(0);for(let i=0;i<N;i++)if(x[i])for(let j=0;j<N;j++)if(x[j])y[plus(i,j)]+=x[i]*x[j];return y;}
 const outside=(x,M)=>x.every((v,i)=>piv.has(i)||v%M===0);
 let W=0;for(let b=1;b<2**free.length;b++)if(outside(square(seed(b)),4))W++;
 for(let d=2;d<=4;d++){
  const M=2**(d+2),t=2**d;
  for(let b=1;b<Math.min(2**free.length,257);b++){
    const Z=seed(b),V=Z.slice();
    for(let j=0;j<4;j++){
     const W=square(V);let balance=0;
     for(const [i,p] of piv){if(i===0)continue;const e=t*W[i]%M;V[p]=Z[p]+e;balance+=e;}
     V[0]=Z[0]-balance;
    }
    const F=square(V).map(v=>-t*v);V.forEach((v,i)=>F[dbl[i]]+=v);
    if(F.every(v=>v%M===0)!==outside(square(Z),4))throw Error("count reduction");
  }
 }
 return [n,m,free.length,W];
}
console.log([[4,1],[4,2],[8,2],[4,4],[2,4]].map(([a,b])=>run(a,b)));
```
