# Unequal split affine norm margins before logs: the exact power filtration

The [partial affine-plane Smith law](https://github.com/eliottcassidy2000/abstract-structures/blob/5bde02847a4ca0b36555876644ecd2f81a02cf87/abstract-concepts/witt-split-noncyclic-partial-margins-exact-smith-and-unequal-depth.md) and [Riemann's equal-precision monomial test and unequal *additive* count](https://github.com/eliottcassidy2000/math/blob/6bf23f41f4cb9df0ec6c9740d1ea8ae1ec53005c/research/witt-split-affine-partial-norm-smith-and-unequal-budgets.md) leave an unequal *multiplicative* case. Its obstruction does not simply occupy all low ramification digits. The relevant mark is the unit-group power filtration; it can lose an obstruction at one digit and pick it up again at the next.

## Any finite abelian group with a flag

Let G be finite abelian, let G=U_0⊃U_1⊃…⊃U_K=1, and put G_k=G/U_k. Give each of r selected directions of F_p² a precision k_i (K=max_i k_i). A reading is the product of the entries in each of its p cosets, in its own G_{k_i}. Write V=G/G^p additively as an F_p-vector space, V_h for the image of U_h, and Δ_h=dim_Fp(V_h/V_(h+1)). Write r_h for the number of directions with k_i>h, and δ(s)=0 for s≤2, δ(s)=(s−1)(s−2)/2 for s≥3.

First require common total products at shared precision. In this compatible space, the exact index of the attainable targets is
```
p^Σ_h Δ_h δ(r_h),        h=0,…,K−1.
```
Every nonempty fiber has exactly
```
|G|^(p²) · p^Σ_h Δ_h δ(r_h) / ( |G| · ∏_i |G_(k_i)|^(p−1) )
```
arrays. To test a specific target, lift it to G with a common total, reduce its bins in V, and choose one basis of V adapted to the flag V_h. On each basis direction of grade h keep exactly the directions with k_i>h and apply the affine homogeneous moment tests there. The choice of arbitrary lifts has no effect on the tests.

**Proof.** Use the common total plus the nonzero-address bins as coordinates in the equal-total lattice. One p-scaled copy of this lattice lies in the integer image by backprojection, as in the two source notes, so over G the only residual test is the image after reducing in G/G^p. On V the image is the linear affine margin image: for each d=1,…,p−1 its moment vector lies in the evaluations of homogeneous degree d on the selected coefficient pairs. Positive-degree moments are independently changeable coordinates on the nonzero-address bins, by the Vandermonde transform. A common total lift always exists, from a deepest reading, and the zero-address bin can be adjusted to impose it. At direction i the free changes of the other bins reduce exactly into V_(k_i); the zero-address adjustment does not affect positive-degree moments. Split this one nested flag by a basis. Grade h coordinates stay prescribed precisely for k_i>h, and the evaluation space projected to those r_h directions has rank min(r_h,d+1). Their deficits sum to δ(r_h) and multiply across the Δ_h independent coordinates. This proves necessity and sufficiency. The common total and free bins give the denominator size; all nonempty fibers of a group homomorphism have the same size. The criterion uses actual products before logs, not a replacement by additive labels for principal units.

## Ramified unit groups and an exact Gaussian example

For G=(O/π^K)^×, use U_h principal units at positive h (and U_0=G). Let f be the residue degree, q=p^f, e=v_π(p), and H=pe/(p−1). The Teichmüller factor contributes Δ_0=0. At h>0, the power calculation in the [ramified determinant profile](https://github.com/eliottcassidy2000/math/blob/89b989b9bcd1f1d08ddad8e700d27f6716277c50/research/fermat-projective-witt-ramified-first-p-power-digit-profile-20261215.md) gives Δ_h=f when h<H and p∤h, zero when h<H and p|h, and zero above H. At h=H integral, Δ_h is one iff −p/π^e has a (p−1)-st root in the residue field; otherwise zero. In the exceptional case the missing coefficient is the scaled Artin–Schreier trace. These statements can also be read from the filtered principal-unit calculation in [Caruso](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/caruso-x.pdf#page=16).

Take p=2 and O=Z₂[i], π=1+i. There are three affine directions, with budgets (5,6,7). The extra conditions occupy h=1,3,4: the h=2 square layer is free, then the obstruction returns at h=3 and the trace layer h=4. Thus the index is eight, not a uniform truncation by the ramification index. The common-total target has 2^21 possibilities, exactly 2^18 attainable, and each has **64** preimages. This is the regular split four-component carrier; it is not a noncyclic extension of a single local field. Unlike the [higher-rank nonlifting determinant mark](https://github.com/eliottcassidy2000/math/blob/660fe8376060d662957e5e681980dcd1b9ff1a59/research/fermat-fixed-projective-fourth-power-nonlifting-ramified-20261215.md), the affine-plane integer cokernel is killed by p, so only first p-powers appear.

Exact exhaustive check of all 64⁴ arrays for the example (zero bin products are a·b, a·c, a·d; store the common product separately):

```js
function replay(){
const pi=([a,b])=>[a-b,a+b],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],add=([a,b],[c,d])=>[a+c,b+d];
const powers=[[1,0]];for(let i=1;i<=6;i++)powers.push(pi(powers[i-1]));
const U=Array.from({length:64},(_,i)=>powers.slice(1).reduce((z,v,j)=>(i>>j&1)?add(z,v):z,[1,0]));
function digits([a,b]){
 let w=0;for(let h=0;h<7;h++){const t=(a+b)&1;a-=t;[a,b]=[(a+b)/2,(b-a)/2];if(h)w|=t<<(h-1);}
 return w;
}
const m=U.map(a=>U.map(b=>digits(mul(a,b)))),seen=new Uint16Array(1<<21);
for(let a=0;a<64;a++)for(let b=0;b<64;b++)for(let c=0;c<64;c++)for(let d=0;d<64;d++){
 const ab=m[a][b],ac=m[a][c],ad=m[a][d],T=m[ab][m[c][d]];
 seen[(ab&15)|((ac&31)<<4)|(ad<<9)|(T<<15)]++;
}
const hist={};for(const n of seen)hist[n]=(hist[n]??0)+1;return hist;
}
const result=replay();
if(JSON.stringify(result)!=='{"0":1835008,"64":262144}')throw result;
```
