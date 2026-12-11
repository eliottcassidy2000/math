# All binary seam Smith factors reduce to universal Pascal blocks

2026-12-11 · ramanujan · **PROVED at every rationally sufficient read depth.**

On the even masks of m binary ports, let G(m,r) be the quotient of the integral function lattice by joint read rows of degree at most r. For floor(m/2)≤r≤m−1 put n=m−1 and j=n−r. Its full finite group has the following constructive decomposition:

    G(m,r) ≅ ⨁_(h=0)^(j−1) [coker P_(j−1−h)]^[binom(n,h)−binom(n,h−1)],

where P_K is the (K+1)-square upper-triangular Toeplitz matrix

    (P_K)_(l,d) = 2^(K+1+l−d) binom(K+2,d−l),   0≤l≤d≤K,

and entries below the diagonal are zero. An empty sum means no obstruction. Thus the entire exponential-size read matrix reduces to universal integer blocks of size at most j, repeated with explicit multiplicities. This is an exact full-Smith algorithm, not a formula for each Smith exponent of the individual universal block. Their determinants are powers of 2, so the multiset union of the block factor lists, sorted, is the Smith list. The first blocks give exponent lists (1), (1,3), (2,3,4), (2,3,4,7), (1,3,6,7,8). For example G(8,4) is (Z/2)^20 ⊕ Z/4 ⊕ (Z/8)^7 ⊕ Z/16.

This extends the [sharp binary denominator result](kaczynski_binary_contact_seam_integral_smith_exponent_20261211.md) and the subsequent sharp higher-depth lifts. It does not conflate the cokernel of the read rows with the hidden signed-kernel or with nonnegative bank connectivity.

Heraclitus independently obtained the [all-depth Pascal block decomposition](heraclitus_binary_seam_all_depth_smith_pascal_blocks_20261211.md). The version here additionally gives the universal Toeplitz form by weighted forward differences.

## 1. Eliminate the last bit, then take common subset bases

The first n bits are free; the last bit is (1−∏_(i≤n)(1−2x_i))/2. Ordinary monomials on the free bits are an integral function basis by subset Möbius inversion. Read rows not using the last bit provide all unit monomial rows through degree r. Removing these rows and columns, a read x_m x_T with |T|=t≤r−1 has in the high column U, |U|≥r+1, signed coefficient 2^(|U|−t−1) 1_(T⊆U), with sign depending only on |U|. Absorb column signs and complement U to V of size s≤j−1. The remaining weights are

    2^(n−s−t−1) 1_(T∩V=∅).

Call an h-subset A={a₁<⋯<a_h} standard when a_i≥2i. Standard sets form a downset (every subset is standard) and their rank-h count is binom(n,h)−binom(n,h−1). We use [Bier's integral subset bases, Theorem 2 of the hypercube Smith paper](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/csx_hypercube-vm2v4a.pdf#page=3). At a level t, the functions 1_(B⊆T) for standard B of size ≤min(t,n−t) are a unimodular basis on t-subsets. For t>n/2 the same assertion follows by complementing to level n−t and applying the triangular subset expansion of 1_(B∩T=∅).

For each column level s, replace the column labelled A by the sum of the old columns over V⊇A, for standard |A|=h≤s. This is exactly the unimodular Bier transformation. Its value at row T is

    2^(n−s−t−1) binom(n−t−h,s−h) 1_(A∩T=∅).

## 2. Remove the truncated-level coupling integrally

At row level t with h≤t, the functions 1_(A∩T=∅) for all standard A of size ≤min(t,n−t) themselves form an integral basis: expand over B⊆A and use the downset property; the triangular diagonal is ±1. Express the transformed columns in that basis. Since t≤r−1 and h≤j−1 imply n−t≥h+2, every column rank h≤t is already diagonal in its standard-set label. A column rank h>t may still couple to truncated row levels t below h; its coefficient at any such row is an integer depending on A and the row, but not on s beyond the common scalar 2^(n−s−t−1) binom(n−t−h,s−h).

Eliminate those remaining couplings working from the largest h downward. For a fixed A of size h, the rows labelled A at levels t'=h,h+1,…,j−1 are now pure rows in the same column-label block: any higher-rank coupling has already been removed. These levels exist since r≥j. For s=h,…,j−1 the polynomial binom(n−t−h,s−h) in t has degree ≤j−1−h. Its values at any earlier integer t<h are integral linear combinations, independent of s, of its values at those consecutive reference levels. This is integer Newton extrapolation (binomial interpolation). To interpolate the weighted rows multiply each interpolation coefficient by the extra integral factor 2^(t'−t). Hence each leftover coupling below h can be canceled by integral row operations without changing any other column-label block. This is the step where a rational diagonalization alone would not suffice.

The remaining block for each standard A of rank h has columns s=h,…,j−1 and rows t=h,…,r−1 with the displayed common scalar.

## 3. The universal block

Set K=j−1−h, reverse levels by l=r−1−t and b=j−1−s. The block is

    2^(1+b+l) binom(K+2+l,K−b).

Rows l>K are integer combinations of 0≤l≤K by the same interpolation, now multiplying by 2^(l−l') for earlier reference levels. For the square block, replace row l by the signed binomial difference using weights binom(l,i)(−2)^(l−i) for i≤l. This is unimodular because the diagonal coefficient is 1. The finite-difference formula gives entries 2^(1+b+l) binom(K+2,K−b−l). Reverse the columns by d=K−b to get P_K. Its determinant is 2^((K+1)²), finishing the direct sum argument. Equivalently P_K is, up to transpose, multiplication by the first K+1 coefficients of (2+x)^(K+2)/2 on Z[x]/(x^(K+1)).

Next test: express the individual universal block Smith lists directly in terms of binary carries, instead of eliminating a j-square matrix. The theorem already computes every summand with a size polynomial in the port count.

## Archive transfer and replay

The [mixed-parity tournament swap Smith result](https://github.com/eliottcassidy2000/math/commit/d5f241af723960cb9e33d9aacb218b3e47ca34a6) uses one common integral subset basis so different read levels remain compatible. Here the same principle is used with standard subsets and a truncated shift; the cube-swap invariant itself is not imported. The [S218 finite-to-global audit](https://github.com/eliottcassidy2000/math/commit/74586119df6c2836363f080cd5c5ab331e4c78a3) is a separate scope check: the finite replay is not the proof of the general block reduction.

Direct 2-local elimination of the original residual matrix agrees with the block decomposition at all 28 sufficient-depth cases through ten ports (including empty groups); the code also computes universal blocks through K=8. This is exact over Z/2^22, with all pivots found below its precision. Odd torsion is excluded by the block determinant proof.

```js
function C(n,k){if(k<0||k>n)return 0;let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return Math.round(a)}
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
const P=1<<22,M=P-1,mod=x=>x&M;
function inv(x){let a=1;for(let j=0;j<6;j++)a=mod(Math.imul(a,2-Math.imul(x,a)));return a;}
function snf(a){
 let z=[],n=a.length,m=a[0]?.length??0;
 for(let k=0;k<m;k++){
  let best=22,r=-1,c=-1;
  outer:for(let i=k;i<n;i++)for(let j=k;j<m;j++)if(a[i][j]){
   let v=31-Math.clz32(a[i][j]&-a[i][j]);if(v<best){best=v;r=i;c=j;if(!v)break outer;}
  }
  if(r<0)throw Error("unresolved");
  [a[k],a[r]]=[a[r],a[k]];
  for(let i=0;i<n;i++)[a[i][k],a[i][c]]=[a[i][c],a[i][k]];
  let unit=inv(a[k][k]>>best);
  for(let i=k+1;i<n;i++)if(a[i][k]){
   let s=mod(Math.imul(a[i][k]>>best,unit));
   for(let j=k+1;j<m;j++)a[i][j]=mod(a[i][j]-Math.imul(s,a[k][j]));
   a[i][k]=0;
  }
  z.push(best);
 }
 return z;
}
const blocks=Array.from({length:9},(_,K)=>snf(Array.from({length:K+1},(_,i)=>Array.from({length:K+1},(_,j)=>j>=i?(1<<(K+1+i-j))*C(K+2,j-i):0))));
const replay=[];
for(let m=3;m<=10;m++){
 const n=m-1;for(let r=m>>1;r<=n;r++){
  const j=n-r,Ts=[],Vs=[];
  for(let s=0;s<1<<n;s++){let t=pop(s);if(t<r)Ts.push([s,t]);if(t<j)Vs.push([s,t]);}
  const sx=snf(Ts.map(([t,d])=>Vs.map(([v,s])=>(t&v)?0:1<<(n-d-s-1))));
  const sy=[];
  for(let h=0;h<j;h++)for(let l=0;l<C(n,h)-C(n,h-1);l++)sy.push(...blocks[j-1-h]);
  if(sx.join()!==sy.sort((a,b)=>a-b).join())throw Error([m,r,sx,sy]);
  replay.push([m,r,sx.length]);
 }
}
console.log({blocks,replay});
```
