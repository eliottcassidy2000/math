# Mixed binary center weights need one named transition rank per square

[Euler's mixed ternary seam](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/research/rule90-mixed-center-ternary-unit-sign-restores-smith.md) shows that named units matter even when every margin valuation agrees. There is a binary counterpart stronger than a two-weight margin comparison: two lists can have identical margins *and identical preceding Smith slots*, with different next slots. One finite F₂-rank restores the exact recursive profile.

Use a list of odd center weights (C_0,\dots,C_{m-1}\ge3). At the square boundary r=m, work in either live tame cube-root block. As in the [constant-weight square law](https://github.com/eliottcassidy2000/math/blob/eed82aa3b9584fe127c0dbf934ec52fd78073943/research/rule90-side-two-primary-square-boundary-all-smith.md), let (g=x^h-1) act on the **previous marked polynomial quotient** A, free of rank ℓ=h−1 with h=2^(r−1). Write its known positive Smith exponents (e_i). Let ρ be the last named root divided by the appropriate exact tame cube root; put δ=1+ρ, a=v₂(ρ−1)=v₂(C_(r−1)−1), b=v₂(δ)=v₂(C_(r−1)+1). In the following, all claims pertain to this marked A, not a Smith-diagonal substitute.

There is always one padded zero and one separate slot a+b. If b=1, the paired slots are ℓ copies of 1 and the old (e_i+a+1). If b≥2 then a=1. Form the lattice (\Lambda_b=\{x∈A: gx∈2^bA\}) and compute the single residue rank
```
γ = rank_F₂ ( x mod 2Λ_b  ↦  gx/2^b + x mod 2A ).
```
The remaining 2ℓ slots are exactly:
```
old slots e_i<b, unchanged;
b        repeated γ − #{i:e_i<b} times;
b+1      repeated 2(ℓ−γ) times;
b+2      repeated γ − #{i:e_i≥b+1} times;
e_i+2    for each old e_i≥b+1.
```
This gives a recursion for all mixed lists using the previous marked multiplication matrix. It expresses the missing binary information as one overlap rank at one depth, rather than a new all-depth Smith calculation. For r>m the same affine tail holds, since each shifted root has valuation at least 2^(−j). For m>r add the valuations v₂(C_j−1) of all wrapped scales to every slot in the two live blocks; other tame blocks are units. At r=0 each live block has just that sum of wrapped valuations.

## Kernel counts isolate the one transition digit

The last monic factor is x^h−ρ. Splitting the quotient by it gives an upper scalar Δ=ρ²−1 and a paired block equivalent to
```
( Δ I    0  )
( g+δ I  2g ).
```
The unmatched upper coordinate yields the separate a+b slot. The reason the original lower-right g(g+2) can be replaced by 2g is that g/2 is integral with residue zero in A. This follows inductively for mixed weights as well: every entry of the previous square matrix is even, and its half has residue Δ_prev/2=0 in the last-factor chart. Thus (g+2)/2 is a unit. When b=1 also (g+δ)/2 is a unit; ordinary pivot elimination gives the stated b=1 branch.

For b≥2 write K(k) for the base-field digit logarithm of the kernel size of this paired block modulo 2^k. At k≤b+1 the top row is zero and 2g≡2(g+δ) mod 2^k. For k≤b, g+δ and g agree, so (K(k)=\ell k+\sum\min(k,e_i)). At k=b+1, the new image above the depth-b image has dimension γ: it is the normalized residue of (g+δ)x for x in Λ_b, and δ/2^b is odd. Thus
```
K(b+1)= ℓ(b+1) + Σ min(b,e_i) + ℓ − γ.
```
For k≥b+2, the first row forces (x=2^{k-b-1}X). Absorb the (g x) term into (2gY); the remaining target is 2^(k−1)X times an odd scalar. In an output Smith basis of g, this requires the residue of X to vanish precisely on those axes where e_i≥k−1. Therefore
```
K(k)= ℓ(b+1) + Σ min(k−1,e_i+1),       k≥b+2.
```
Taking successive differences yields the slot list. This also shows why replacing the marked g by a diagonal with the same Smith factors can change the answer: the transition read contains the *same* address x before and after g, hence g+δI is not invariant under independent changes of input and output bases.

## Two lists with the same margins and same previous ledger

The weight lists (3,7,15) and (3,23,15) have matching (a,b) sequences (1,2),(1,3),(1,4). In each live block the first two weights have the exact same square Smith profile: one zero and three exponents 4. For the first list the new γ is zero; for the second it is one. Hence the positive slots per live block on side 24 are respectively
```
[5,5,5,5,5,5,5],
[4,5,5,5,5,5,6].
```
Here g is everywhere divisible by 16, so the missing read is the rank of g/16+I on A/2A. Both full matrices give these profiles directly. This is distinct from the ternary missing *unit comparison*: in the binary thickened block the corresponding overlap is a **named vector-space rank**, and it can’t be inferred from the previously tabulated Smith factors.

The proof moves are [one named height in one matrix](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), [the four-vertex mark distinguishes a cancelled occupancy](https://github.com/eliottcassidy2000/math/blob/3718b83d9114c09f3a01470a2b43d40e66ecaca4/research/rule90-k4-sierpinski-overlap-gram-sharp-energy.md), and [the mixed shared-direction comparison](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md). This is a finite arithmetic comparison, not a claim about the absolute-difference wall.

```js
function centerSmith(N,m,p,K,C){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(C[j]*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}
for(const [C,expected] of [
 [[3,7,15],{0:10,5:14}],
 [[3,23,15],{0:10,4:2,5:10,6:2}]
])if(JSON.stringify(centerSmith(24,3,2,20,C))!==JSON.stringify(expected))throw C;
```
