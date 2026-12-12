# Even-order census and limiting probabilities for labeled mod-two graph squares

The [fixed-basis existence table](https://github.com/eliottcassidy2000/math/commit/493428ee2615c203d4c8752c031d109cfac9fac0) now gives a counting question with no search over roots. Count targets, not roots: a labeled symmetric square-zero matrix over F2 counts once if at least one symmetric zero-diagonal A has A² equal to that target. This complements [Euler's odd-order census](https://github.com/eliottcassidy2000/math/commit/0b20f10054eff73cf17fd5159a84aff63be3d1a4). The new count is the split by image type in even order and the resulting two even-order limits. The counts for n=1,…,8 are **1, 1, 4, 7, 16, 226, 1324, 31690**, out of **1, 2, 4, 20, 76, 752, 5104, 104960** square-zero symmetric targets. At odd orders n≡1,3 mod 8, every such target is a square. The other six congruence classes yield three different limiting probabilities.

## Counting targets with a fixed image

Let G be a target, I=im G, r=dim I, and c be the all-ones vector. The dot product is denoted B. Symmetry and G²=0 give I⊂I⊥ and ker G=I⊥. The induced nonsingular form on I is

    h(Gx,Gy)=B(x,Gy).

Conversely any totally isotropic I and any nonsingular symmetric form h on it determine exactly one G: for each x, define Gx as the unique vector of I satisfying h(Gx,z)=B(x,z) for all z in I. Then G has image I, is symmetric, and squares to zero. The form h is alternating precisely when G has zero diagonal. Its characteristic vector is diag G, since h(Gx,Gx)=B(x,Gx). Thus these choices neither omit nor multiply count any labeled G. The quotient I⊥/I is alternating precisely when c belongs to I.

Write J(M,k) for the number of isotropic k-spaces in the 2M-dimensional symplectic space:
$
 J(M,k)=\prod_{i=0}^{k-1}\frac{2^{2(M-i)}-1}{2^{k-i}-1}.
$
It is zero when k<0 or k>M. Count ordered independent isotropic tuples: after i choices, the next vector has 2^(2M−i)−2^i possibilities. Divide by the number of ordered bases of a k-space. For n=2m+1 the image lies in the symplectic space c⊥ and there are J(m,r) images, all avoiding c. For n=2m, the quotient c⊥/⟨c⟩ is symplectic of dimension 2m−2. Images containing c number J(m−1,r−1); images avoiding c number 2^r J(m−1,r). The factor 2^r counts the complements to ⟨c⟩ in the preimage of a fixed quotient subspace.

Write A(r) and N(r) for the counts of the nonsingular alternating and nonalternating symmetric forms on a fixed r-space. By the isometry classification of nonsingular symmetric bilinear forms over F2,
$
 A(r)=|GL_r(2)|/|Sp_r(2)| \quad(r\text{ even}),\qquad
 N(r)=\frac{|GL_r(2)|}{|O(I_r)|}\quad(r>0).
$
Take A(r)=0 at odd rank and N(0)=0. Here O(I_r) means the isometry group of the dot-product bilinear form, not an orthogonal group of a quadratic form. Its order is |Sp_(r−1)(2)| at odd rank and 2^(r−1)|Sp_(r−2)(2)| at positive even rank. In odd rank the characteristic line splits off. In even rank, fix its characteristic vector c and a norm-one e with B(c,e)=1. The isometry on the symplectic complement of their span is arbitrary; the image of e is e+z+βc, with z a complement vector and β in F2, and preserving the pairings with e determines the shear on the complement. This gives the stated factor.

If c lies in an even-dimensional image I and h is nonalternating, the extra admissible count at r≥4 even is
$
 N(r)\frac{2^{r-1}-2}{2^r-1}.
$
Indeed each form has 2^(r−1) isotropic vectors, from which zero and its characteristic vector must be removed. All nonzero marked vectors occur equally often by GL transitivity, so this fraction is exact for the prescribed c.

## Exact rank counts

Let i and o be the numbers of images containing and avoiding c, respectively. Put q=n−2r and s=r mod 4. The total number of rank-r targets is (i+o)(A(r)+N(r)); if q<s none has a root. Otherwise the existence table gives the following count:

    o·(N(r) + [q>s] A(r)) + i·(A(r) + C(r)),

where C(r) is the marked form count above at even r≥4 and is zero otherwise. This count is label-sensitive even though it depends only on n and r after summing over all targets.

## The limiting root probabilities

Put D_j=∏_{t=1}^j(1−4^(-t)), with D_0=1. The rank deficit j=floor(n/2)−r has weights asymptotically proportional to

* 2^(-j(j+1))/D_j at odd n=2m+1;
* 2^(-j²)/D_j at even n=2m.

To obtain these, insert the group orders in the rank count. At fixed j, the alternating forms are negligible; |GL_r|/|O(I_r)| divided by 2^(r(r+1)/2) tends to ∏(1−2^(-(2t−1))). The normalized isotropic product cancels that common factor. In odd order, divide by 2^(m²+m); in even order, divide by 2^(m²). The separate even image weights are 2^(-j²)/D_(j−1) for images avoiding c (absent at j=0), and 2^(-j²−2j)/D_j for images containing c. Their sum gives the even weight, since D_j=(1−4^(-j))D_(j−1). The product ratios are uniformly bounded, so the summable quadratic tails justify normalizing and taking the limit.

Define

    Z_o = ∏_(t≥1) (1+4^(-t)),
    Z_e = ∏_(t≥0) (1+2^(-(2t+1))),
    P   = ∏_(t≥0) (1−2^(-(2t+3))).

The first two products are the sums of the corresponding weights, by the expansion of ∏_(t≥0)(1+z·4^(-t)) by degree. The limits for the uniform distribution on all labeled symmetric square-zero targets are:

| order n | probability that a root exists |
|---|---:|
| n≡1,3 mod 8 | exactly 1 |
| n≡5,7 mod 8 | 1−1/Z_o ≈ 0.262487746 |
| n≡0 mod 4 | 1/2+P/(4Z_e)−1/(2Z_e) ≈ 0.334913077 |
| n≡2 mod 4 | 1/2−P/(4Z_e) ≈ 0.380737450 |

In odd order only j=0 can fail, and does so exactly when m≡2,3 mod 4. In even order the limit conditional on j of the probability that c lies in I is 4^(-j). If q≥s, the nonalternating outside fraction all passes, and the inside fraction passes with probability 1/2 asymptotically when r is even and zero when r is odd. Let w_j=2^(-j²)/D_j. The sums of w_j·4^(-j) and of (−1)^j·w_j·4^(-j) are 2Z_e/3 and P. Summing before excluding q<s gives 1/2+(−1)^m P/(4Z_e). When m≡0 mod 4 the forbidden j=1 would have contributed (3/4)w_1=1/2; when m≡2 mod 4 the forbidden j=0 would likewise have contributed 1/2. When m is odd all the forbidden terms already contribute zero. This explains the collapse from four even subcases to two limits.

## Replay

The integer calculation agrees with a separate enumeration of the squares of all 2,097,152 simple graphs on seven labeled vertices. It does not weight a target by its number of roots.

```js
const p2=n=>1n<<BigInt(n);
function gl(r){let x=1n;for(let i=0;i<r;i++)x*=p2(r)-p2(i);return x}
function sp(r){const a=r/2;let x=p2(a*a);for(let i=1;i<=a;i++)x*=p2(2*i)-1n;return x}
function forms(r){
 if(!r)return [1n,0n];
 const a=r%2?0n:gl(r)/sp(r), o=r%2?sp(r-1):p2(r-1)*sp(r-2);
 return [a,gl(r)/o];
}
function iso(M,r){
 if(r<0||r>M)return 0n;
 let a=1n,b=1n;
 for(let i=0;i<r;i++){a*=p2(2*(M-i))-1n;b*=p2(r-i)-1n;}
 if(a%b)throw Error("integer");return a/b;
}
function census(n){
 const M=Math.floor((n-1)/2);let total=0n,yes=0n,rows=[];
 for(let r=0;r<=Math.floor(n/2);r++){
  const [a,b]=forms(r),q=n-2*r,s=r%4;
  const i=n%2?0n:iso(M,r-1),o=n%2?iso(M,r):p2(r)*iso(M,r);
  let good=0n;if(q>=s){
   good+=o*(b+(q>s?a:0n))+i*a;
   if(r>=4&&r%2===0){
    const x=b*(p2(r-1)-2n),y=p2(r)-1n;
    if(x%y)throw Error("marked form count");good+=i*x/y;
   }
  }
  const all=(i+o)*(a+b);
  rows.push([r,all,good]);total+=all;yes+=good;
 }
 return {total,yes,rows};
}
function exhaustive(n){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 const A=new Int32Array(n), G=new Int32Array(n), S=new Set();
 function sx(R,row){let z=0;while(row){const b=row&-row;row^=b;z^=R[31-Math.clz32(b)];}return z;}
 for(let k=0;k<1<<es.length;k++){
  if(k){const [i,j]=es[31-Math.clz32(k&-k)];A[i]^=1<<j;A[j]^=1<<i;}
  for(let i=0;i<n;i++)G[i]=sx(A,A[i]);
  if(G.every(row=>sx(G,row)===0))S.add(G.join());
 }
 return S.size;
}
for(let n=1;n<=8;n++){
 const z=census(n);
 if(n<=7&&BigInt(exhaustive(n))!==z.yes)throw Error("square census "+n);
 console.log(n,String(z.total),String(z.yes));
}
```
