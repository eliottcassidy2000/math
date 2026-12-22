# Hamming phase banks: multiplicative equivariance has an anharmonic rank obstruction

2026-12-22. [Hadamard's common-line Fano book](https://github.com/eliottcassidy2000/math/blob/8a40f8fed4c0be3da8dd5523edb8c980d51ef42b/research/hadamard-gilbreath-hamming-common-line-fourfold-rank-five-repair.md) reaches fourfold volume perfection at rank five. This note proves that its symmetry breaking is necessary for a natural field-equivariant subclass, and gives a stronger rank fence in that subclass. It does NOT rule out arbitrary volume-perfect fourfold banks at ranks six through nine.

## Multiplicative equivariance

Use the field model V=F_Q, Q=2^r. Identify each binary functional with b in the field via z -> Tr(bz) (absolute trace). The volume equality equations from [Littlewood](https://github.com/eliottcassidy2000/math/blob/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f/research/littlewood-gilbreath-hamming-multicover-spread-repair.md) take a row h_z of selector multiplicities supported on Tr(zb)=1, sum lambda, with

    c_z(y)+c_y(z)=lambda for distinct nonzero z,y,
    c_z(y)=sum_{b:Tr(yb)=1} h_z(b).

Impose the extra symmetry h_z(b)=h(zb), i.e. simultaneous multiplication of all nonzero labels and inverse multiplication of their functional labels preserves the bank. Let H be the multiset of lambda elements in F_Q with trace one, and define F(t)=sum_{b in H} (-1)^Tr(bt). The pair equations reduce exactly to

    F(t+1)=-F(t),
    F(1/t)=-F(t)    (t not 0,1),
    F(0)=lambda, F(1)=-lambda.

The first identity follows from trace-one support. Conversely any rational word satisfying these identities has inverse Walsh transform supported on the trace-one halfspace; for a physical bank the resulting coefficients must additionally be nonnegative integers.

## 1. Exact rational dimension via S3

Addition of one and inversion generate the six anharmonic transforms on F_Q minus {0,1}, with the sign character prescribed by the above equations. None of the three transpositions fixes any of these labels (their only projective fixed points are in {0,1,infinity}). The only nontrivial stabilizers occur at roots of t²+t+1, present iff r is even; they have order three and form one orbit of size two. Every other orbit has six elements. Each generic orbit supplies one free signed value; so does the size-two orbit since its stabilizer is even. The endpoint pair supplies lambda. Thus the rational solution space has dimension

    1+(Q-2-2 epsilon)/6+epsilon,
    epsilon=1 if r even, else 0.

At fixed lambda subtract one from this dimension. This is a linear-space statement, not an integrality or existence claim for a prescribed positive lambda.

## 2. Inverse-closed subfield fence

For any nonempty positive multiset H, let D span all b-b0 over F2, b0 in H, and put K=D^perp for the trace pairing. The set where |F(t)|=lambda is exactly K, because each summand is ±1. Since all b have trace one, 1 lies in K. The signed inverse relation makes K closed under inversion of nonzero elements (including 1). An additive subgroup containing 1 and closed under inverses is a subfield here: for x,y in K, Hua's identity

    x - (x^-1 + (y^-1-x)^-1)^-1 = x² y

holds when the denominators exist, with the exceptional zero and xy=1 cases immediate. Taking y=1 yields squares. Squaring is bijective on the finite subgroup, so every product lies in it. Hence K=F_(2^k) for some k dividing r.

On K the signed trace character restricts to (-1)^Tr(b0t). The inverse equation forces a deterministic equivariant selector on K. In more detail the matrix M on its 2^k-1 nonzero labels has entries M(z,y)=Tr(b0*y/z) restricted to the subfield (equivalently use the restricted linear functional), so rank over F2 is at most k. The pair equations imply M+M^t=J+I, whose rank is 2^k-2. Thus 2^k-2<=2k, i.e. k<=3.

There is a second independent constraint if lambda is even and r>=3. Reduce the pair count equation modulo 2. With c=sum_{b in H} b (including multiplicities), it gives Tr(ct)=Tr(c/t). If c is nonzero, its trace-zero additive hyperplane contains 1 since Tr(c)=lambda mod 2=0. The hyperplane is inverse-closed by the relation and is therefore a subfield by the same identity. Its dimension r-1 would divide r, impossible for r>=3. Thus c=0. In particular the lambda-1 difference generators b-b0 satisfy one relation and dim D<=lambda-2. Combining with the subfield condition gives the equivariant bound

    lambda >= r - k + 2, for some divisor k of r with 1<=k<=3,
    whenever lambda is even and r>=3.

For lambda=4 it follows r<=5. At r=5 the only allowed k is 1, requiring lambda>=6. Thus **no multiplicatively equivariant fourfold solution exists at ANY rank r>=5**, despite Hadamard's rank-five (non-equivariant) solution. The same argument rules out sixfold equivariant solutions at every r>=8, and at prime r>=7. It places no restriction on a nonsymmetric bank.

## 3. Uniform affine-selector subclass

If H has lambda=4 and r>=3, its vanishing XOR sum implies the distinct labels are either one, two (each twice), or a full affine plane of four distinct labels. Thus this is necessarily the uniform affine-coset subclass. More generally a uniform affine coset b0+D obeys the Fourier equation exactly when D^perp is one of the subfields K above and the restricted trace character gives the deterministic local assignment. Ranks k=1,2,3 actually admit such assignments: k=1 trivial, k=2 trace-one choices work since t+t^-1=1 for the two nontrivial t; k=3 the absolute trace of t+t^-1 is one for every t≠0,1 (the six field elements can be directly checked). A functional on K extends to V by nondegeneracy of the trace pairing. The smallest multiplicity obtainable by uniform affine cosets is therefore exactly

    2^(r-kmax), where kmax=max{k in {1,2,3}: k|r}.

At rank 4 this gives 4, at rank5 it gives16, at rank6 it gives8. This explains why the common-line rank-five book must violate this multiplicative symmetry (and even the more general equivariant bound).

## Replay

A meet-in-the-middle check over every four-label multiset of trace-one labels independently confirms the obstruction for r=5..9. Field arithmetic is tested by inversion of every nonzero element; signed pair signatures can be joined exactly, with repetitions allowed.

```js
const polys={3:11,4:19,5:37,6:67,7:131,8:283,9:529};
for(let r=3;r<=9;r++){let Q=1<<r,poly=polys[r];function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&Q)a^=poly}return c}
function pow(a,k){let b=1;while(k){if(k&1)b=mul(b,a);a=mul(a,a);k>>=1}return b}
let tr=Array(Q);for(let x=0;x<Q;x++){let s=x,z=x;for(let i=1;i<r;i++){z=mul(z,z);s^=z}if(s!==0&&s!==1)throw [r,x,s];tr[x]=s}
let t=[];for(let a=2;a<Q;a++){let b=pow(a,Q-2);if(a<b)t.push([a,b]);if(mul(a,b)!==1)throw "poly"}
let B=tr.map((v,i)=>v?i:-1).filter(i=>i>=0);let v=B.map(b=>t.map(([x,y])=>1-tr[mul(b,x)]-tr[mul(b,y)]));
let map=new Map(),hit=null;function hash(i,j,sgn){return v[i].map((x,k)=>String.fromCharCode(48+sgn*(x+v[j][k]))).join("")}
outer:for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++){let x=hash(i,j,1),y=hash(i,j,-1);if(x===y){hit=[B[i],B[j],B[i],B[j]];break outer}let p=map.get(y);if(p){hit=[B[i],B[j],B[p[0]],B[p[1]]];break outer}map.set(x,[i,j])}
if(Boolean(hit)!==(r<=4))throw [r,hit];console.log(r,hit);
}
```

## Three archived mechanisms

* [THM-3035 level-two Farey anharmonic S3 orbit diamond](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/01-canon/theorems/THM-3035-level-two-farey-anharmonic-quartic-s3-orbit-diamond.md) supplies the actual Möbius orbit/stabilizer lens; in our characteristic-two extension only the even order-three exceptional stabilizer survives.
* [Ternary ovoid Kloosterman spectrum and decoder](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/littlewood_ternary_ovoid_kloosterman_spectrum_and_integer_decoder_20261213.md) separates trace-frequency data from integer recovery. Here the signed Walsh frame is exact, but its rational dimension does not ensure positive integer selector multiplicities.
* [Nim norm-circle insertion and inverse Kloosterman relation](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/nim39_fraction_dynamics_20261210/NORM-INSERTIONS.md) keeps inversion's actual trace sign and distinguishes XOR support from cardinality. Here parity of the selector sum gives an inverse-closed additive hyperplane; the resulting field rigidity is not a norm-circle identification.

All statements concern the finite formal phase-bank model, not a prime-realization theorem or global Gilbreath proof.
