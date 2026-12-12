# Closing the Fibonacci tape adds one global covariance term

For an [open legal Fibonacci tape](./littlewood_zeckendorf_ferrers_covariance_order_recovery_20261212.md), inverting the covariance reveals the path of consecutive digit positions. Close the same adjacency guard around a cycle: a word remains legal only if its last and first bits are not both one. The covariance no longer has a strictly sparse inverse, but the exact obstruction is **one constant rank-one term**. Removing that term recovers the physical cycle, including the closure seam.

Use m>=3 positions, N=F_(m-1)+F_(m+1) cyclically legal words, covariance K of uniform digits, cyclic shift S, and all-ones matrix J. The exact rational identity is
```
(3I+S+S^(-1)) K = (F_m/N) I + (-1)^m J/N².
```
Writing G=3I+S+S^(-1), both sides are invertible: covariance is positive definite because the support includes zero and every singleton, and G is positive definite. On the zero-sum subspace K is exactly (F_m/N) G^(-1); on the constant mode it differs by the indicated signed correction. In all coordinates, its inverse is
```
K^(-1) = (N/F_m) G - 5 (-1)^m N / [F_m (F_m N + (-1)^m m)] J.
```
For m>=4, the off-diagonal entries have exactly two values. The larger ones are precisely adjacent pairs, so even if the positions were permuted, their cyclic order is recovered up to dihedral relabeling. For m=3 all pairs are adjacent. This is a second-moment reconstruction, not reconstruction of an input tape from one local statistic.

## Transfer proof

The legal words are encoded by the symmetric matrix M=[[1,1],[1,0]], with N=tr(M^m). Its eigenvalues are phi and psi=-1/phi. Put q=psi/phi. The projection E onto bit 1 in this eigenbasis has diagonal entries a,b with a+b=1, ab=1/5 and (a-b)^2=1/5; its squared off-diagonal entry is ab. The occupancies at positions zero and l have unnormalized product mean tr(E M^l E M^(m-l)), and the mean at one position is tr(E M^m)/N. Multiplying in the two eigenlines and subtracting that mean squared gives
```
K(0,l) = [q^l + q^(m-l)] / [5(1+q^m)] + q^m/[5(1+q^m)^2].
```
The first term is a cyclic Green kernel: away from zero it satisfies the local recurrence imposed by (1+q²)I−q(S+S^(-1)); at zero the resulting impulse has magnitude (1−q²)(1−q^m)/[5(1+q^m)]. Since q+q^(-1)=−3, this local operator is −q G. Dividing by −q gives F_m/N for the impulse. The constant term is (-1)^m/(5N²) because phi*psi=−1, and G acts by 5 on constants. This gives the identity and its rank-one inverse correction.

## Exact Smith factors of the local correction operator

[Hadamard's concurrent closed-ring note](https://github.com/eliottcassidy2000/math/commit/e0aff768664ea2eb864855bc3b756ef3aaaa8618) independently obtains the covariance reconstruction. The integer operator further has Smith factors (1 repeated m−2 times, F_m, 5F_m). Thus local rational reconstruction becomes singular modulo a prime exactly when it is 5 or divides F_m. The 47-word ring has factors 21 and 105. They belong to the correction operator, not directly to the centered covariance.

In the integer cokernel eliminate successive generators using x_(i+1)=-3x_i-x_(i−1). The remaining two closure conditions are presented by B^m−I, for a companion of t²+3t+1. Use B=−Q² with Q=[[1,1],[1,0]]; e_1 and B e_1 form a unimodular basis, so B is such a companion. With s=(-1)^m, the Fibonacci entries of Q^m give
```
B^m-I = s Q^m (Q^m-adj(Q^m))
      = s Q^m F_m [[1,2],[2,-1]].
```
Since Q is unimodular and the last fixed 2×2 matrix has an entry 1 and determinant −5, the Smith factors follow. Also det G=5F_m², so the displayed Green identity gives
```
det(N²K) = (F_m N)^(m−1) (F_m N + (-1)^m m) / (5 F_m²).
```

In the eight-position example the open footprint was 55 and the [cyclic zero-fiber footprint](https://github.com/eliottcassidy2000/math/commit/9540d76d65bfd7727ad3d8932b9f03aa4c385df9) 47. The exact closure here explains another difference between the same two footprints: one global covariance correction sits above a local path-to-cycle replacement. It is not a new statement about prime-gap magnitudes.

```js
const F=[0n,1n];for(let i=2;i<=18;i++)F.push(F[i-1]+F[i-2]);
for(let m=3;m<=15;m++){
 let count=0n,ones=0n;const both=Array(m).fill(0n);
 for(let x=0;x<2**m;x++)if(!(x&(x>>1))&&!((x&1)&&(x>>(m-1)&1))){
  count++;if(x&1){ones++;for(let l=0;l<m;l++)both[l]+=BigInt(x>>l&1);}
 }
 if(count!==F[m-1]+F[m+1]||ones!==F[m-1])throw Error("counts");
 const G=both.map(j=>j*count-ones*ones),sign=(-1n)**BigInt(m);
 for(let l=0;l<m;l++)if(3n*G[l]+G[(l+1)%m]+G[(l+m-1)%m]!==sign+(l===0?F[m]*count:0n))throw Error("exact identity");
}
console.log("cyclic Fibonacci Green identity verified exactly through 15 sites");
```
