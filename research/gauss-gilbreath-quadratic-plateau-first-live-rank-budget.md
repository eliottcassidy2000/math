# Rank gives a sharp first-live position on quadratic dyadic plateaus

This complements [Lagrange's whole-height quadratic count](https://github.com/eliottcassidy2000/math/blob/05273ea2bfa65cadda89cf3518081f0214d27f6f/research/lagrange-gilbreath-dyadic-plateau-quadratic-rank-screen.md) and the [serial renewal test](https://github.com/eliottcassidy2000/abstract-structures/blob/3e7bcc7b058be1040b83ad8314241ec4e890481f/abstract-concepts/gilbreath-whole-row-reset-serial-renewal.md). Use the usual low-bit-first numerical indexing x=Σ2^i x_i on the m-bit cube, and let q be a nonzero quadratic Boolean live register. Let 2k be the rank of its alternating polar matrix. For k≥1:

* The **latest possible first 1**, over rank-2k registers, is at index **3·2^(m−k−1)**.
* Among **balanced** rank-2k registers it is only **3·2^(m−k−2)**. This case requires m≥2k+1. Both bounds are attained.

The rank-zero nonconstant case is affine and has latest first 1 at 2^(m−1); the constant-one register first lights index 0. If the physical sweep reverses the register, complement all input bits of q first. The alternating rank and balance are unchanged.

## First-live proof

The first live index equals the least numerical mask of any nonzero algebraic-normal-form coefficient: evaluating at that mask includes no earlier nonzero coefficient, and no earlier input can contain it. A quadratic monomial i,j has mask 2^i+2^j.

Split the variables into the top k−1 and the rest. The largest two masks of individual variables in the rest are 2^(m−k) and 2^(m−k−1). If the first live mask exceeds their sum, there are no quadratic edges between the remaining variables, giving rank at most 2(k−1), contradiction. For equality, pair those two central variables, and pair every one of the k−1 higher variables with a distinct lower one. The sum of the k products has rank 2k and the desired first live index.

For the balanced case suppose the first live mask exceeds 3·2^(m−k−2). In the lower part of the same split, every quadratic edge must now meet its highest variable: two others together have mask at most that threshold. The only possible lower linear coefficient is on that same highest variable; constant is zero. The lower block C is a nonempty star of rank two, since C=0 would again make full rank ≤2(k−1). Its polynomial vanishes on ker C (all vectors in ker C have star center zero). Write B for cross-block edges. Equality of the rank bound forces B restricted to ker C to have rank k−1: after splitting out the two nonsingular coordinates of C, the rank on the remaining top/ker C matrix is at most (k−1)+rank(B restricted to ker C). A full radical vector must therefore have all top coordinates zero, and its lower coordinates lie in ker C. Thus q vanishes on its radical and cannot be balanced. Indeed its character sum squared is 2^m times the character sum over the radical of q(x)+q(0), which is then nonzero. To attain the bound, leave the highest variable as a free linear term and use the first construction on the remaining m−1 variables. This argument counts 0-based indices, not prefix lengths rounded to dyadic blocks.

## kth live read, and recognition from coarse colors

Given q, a prefix count is easy without materializing the register: split the numerical prefix into at most m dyadic subcubes, substitute their fixed high bits into q, and compute each weight using quadratic elimination on the remaining affine face. The character sum squared above gives the magnitude. The sign is given by the product of two-variable sums after splitting into symplectic pairs and a radical. Hence one can locate the kth live index with just m nested face-count calls: count the lower half, enter it if the kth bit is there, otherwise subtract that count and enter the upper half. A global rank/sign count alone cannot make this decision (x_0 and x_(m−1) are both balanced but first light at 1 and 2^(m−1)).

For recognition, once a row interval has been certified binary, its values are known from exact parity of the raw colors. Let b be that binary plateau and let A=Zb be the left register. Under x→1−x, each left mark S contributes the monomial indexed by the complement of S to the right register. Thus right degree ≤2 iff A_S=0 for every |S|≤m−3. Since Z is triangular on this downset and equals its inverse, this is equivalent to **b_S=0 at those same named Hamming indices**. One can query them directly from the Rule 90 parity tape. This detects eligible known binary plateaus from coarse leading-gap labels; it does not by itself certify the underlying integer row is binary.

Exact exhaustive replay through dimension 5:
```js
console.log((()=>{
function GO(m){const N=1<<m,mon=[0];for(let i=0;i<m;i++)mon.push(1<<i);
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)mon.push((1<<i)|(1<<j));
const D=Array(1+m).fill(-1),E=D.slice();
for(let b=1;b<(1<<mon.length);b++){const A=Array(m).fill(0);let t=1+m,c=0,p=N;
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++,t++)if((b>>t)&1){A[i]|=1<<j;A[j]|=1<<i;}
let r=0;for(let j=0;j<m;j++){let i=A.findIndex((v,i)=>i>=r&&(v>>j&1));if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];for(let l=r+1;l<m;l++)if(A[l]>>j&1)A[l]^=A[r];r++;}
for(let x=0;x<N;x++){let y=0;for(let i=0;i<mon.length;i++)if((b>>i&1)&&((x&mon[i])===mon[i]))y^=1;if(y){p=Math.min(p,x);c++}}
D[r]=Math.max(D[r],p);if(2*c===N)E[r]=Math.max(E[r],p);}
return [m,D,E];}
return [2,3,4,5].map(GO);
})());
```
