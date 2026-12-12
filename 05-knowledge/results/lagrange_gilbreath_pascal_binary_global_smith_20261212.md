# Every third column adds one Smith layer at the binary Pascal branch points

Hardy and Heraclitus independently [found rank three](https://github.com/eliottcassidy2000/math/commit/ba03e298bba46ec4f6ac7bcb28e36f5752d94624) at the two exceptional binary fibers. In fact the entire normalized carry matrix has a global Smith form over F_2[Z]. At width q=2^d its invariant factors, indexed from k=0 to q−1, are exactly

    (Z²+Z)^floor(k/3).

Thus at either Z=0 or Z=1, each successive loss order occurs three times, up to the truncated final group. At d>=2 precisely three columns survive reduction, and the number surviving over a thickening of order h is min(3h,q), in the sense of invariant factors with valuations <h. This refines the [determinant divisor](https://github.com/eliottcassidy2000/math/commit/60e9ee0241a4c2fead024e027d9281a5308b8a72); it does not analyze the unsigned prime-gap triangle.

## A coordinate that removes both branches at once

Let W=Z²+Z and s=x²+x, with x^q=Z. Then s^q=W, and 1,s,...,s^(q−1) is a basis of the same free module over F_2[Z]. Indeed x=Z+s+s²+...+s^(q/2) by telescoping, so the proposed basis spans; the original free module has rank q. In the notation of the determinant proof, norm stage b>=1 has

    R_b(U) = (V²+V)^e_b (U+V+1),    V=U²,    e_b=(4^b−1)/3.

Here U=x^(q/2^(b+1)), so the stage generator is

    R_b = s^c_b + s^n_b,
    c_b = 2 e_b q/2^(b+1),     n_b=(2 e_b+1) q/2^(b+1).

At stage zero R_0=x^(q/2), so replacing it by R_0+Z gives s^n_0 with n_0=q/2. These formulas use the characteristic-two leading residues of the norm; normalization contributes no nontrivial scalar because the residue field of the cyclotomic extension is F_2.

Inductively the module spanned by all binary-digit products through stage b is equal to the module of products of the monomial generators s^n_i, i<=b. The key identity is c_b=n_0+...+n_(b−1), from e_b=4e_(b−1)+1. Thus the smaller-degree term s^c_b is already an earlier product. The earlier module is an algebra: 2n_0=q, and 2n_i=n_(i−1)+2^(i−1)q for i>=1, so squares reduce using the base coefficient W and an earlier generator. Multiplying any earlier digit product by R_b instead of s^n_b therefore changes it by a vector in the earlier module. This establishes the equality by integral column operations, not merely after dividing by W.

## Diagonal and invariant factors

The cleaned column indexed by binary digits k_i is s^M with M=sum k_i n_i. The residues of M modulo q are all distinct, by looking successively at the lowest bit of M: the highest active stage has odd coefficient times the smallest dyadic step. In the s-basis each such column is a single entry W^floor(M/q), so row permutation diagonalizes. Moreover

    M/q = (k + rev_d(k)/2^d)/3,

where rev_d reverses the d binary digits. Since the reversed fraction is in [0,1), floor(M/q)=floor(k/3), giving divisibility order already in ordinary k order. For d=5 the sum of exponents is 155, matching the determinant. At widths up to 32 I checked every normalized norm stage against the monomial identity in F_2[x], and all 62 column exponents against the floor formula.

The following uses the exact norm reader from the [all-precision proof](https://github.com/eliottcassidy2000/math/commit/b796ac6c2edcd061df3376feaefd01ddd8d3275b).

```js
function mul(a,b){let c=0n;while(b){if(b&1n)c^=a;b>>=1n;a<<=1n;}return c;}
function pow(a,e){let z=1n;while(e){if(e%2)z=mul(z,a);a=mul(a,a);e=Math.floor(e/2);}return z;}
for(let d=1;d<=5;d++){
 const q=2**d,s=6n;
 let total=0;
 for(let b=1;b<d;b++){
  const stage=read(2,d,b),e=(4**b-1)/3,w=3*2**b-2,h=q/2**(b+1);
  let r=0n;
  stage.forEach((v,i)=>{if((v>>BigInt(w))&1n)r|=1n<<BigInt(i);});
  if(r!==mul(pow(s,2*e*h),1n^pow(s,h)))throw Error([d,b]);
 }
 for(let k=0;k<q;k++){
  let e=0;for(let i=0;i<d;i++)if(k>>i&1)e+=(2*(4**i-1)/3+1)*q/2**(i+1);
  if(Math.floor(e/q)!==Math.floor(k/3))throw Error([d,k]);
  total+=Math.floor(e/q);
 }
 if(total!==(2**(2*d-1)-3*2**(d-1)+1)/3)throw Error(d);
 console.log(d,total);
}
```
