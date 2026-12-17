# Certified low-bit dilation of the Pascal coefficient–output frontier

Write F(n,k) for the minimum unpunctured output support of the apex-one subset-zeta transform on the prefix [0,n), with at most k coefficients. Let P(n,k) be the same minimum restricted to coordinate products. Hardy found [nine product failures through width 24](https://github.com/eliottcassidy2000/math/blob/b2f58d49fb2b8b49e20991164bb29ab3794d5e30/research/hardy-gilbreath-pascal-budget-nonproduct-infinite-family.md); Weil's [3-times-dyadic frontier](https://github.com/eliottcassidy2000/math/blob/78851c496ea003302faa999f42c42f96def7621d/research/gilbreath-three-times-dyadic-full-truncated-budget-frontier.md) settles the main odd-budget family. The marked dilation below certifies all nine rays and every exact F cell derived from width at most 24 in the binary field.

## General certificate (any field)

For one low-bit dilation,
```
min(F(n,k), 2 F(n,2k)) <= F(2n,2k) <= F(n,k).
P(2n,2k) = min(P(n,k), 2 P(n,2k)).
```
For the upper bound on F, tensor a witness with 1−x_low. For the lower bound write the coefficient polynomial a+x_low b, with budgets A and B. The even and odd output sheets on [0,n) are the transforms of a and a+b, respectively.

- If A<=k, the even sheet alone costs at least F(n,k).
- Otherwise B<k. If b has nonzero constant, normalize it by that constant. Its transform is the difference of the two observed sheets, so their total weight is at least F(n,k).
- If b has zero constant, both observed sheets have constant coefficient one in their defining polynomials, each with at most 2k terms. Each costs at least F(n,2k).

For the coordinate-product identity, if the low factor is selected it doubles coefficients and leaves output support alone. If it is not selected it doubles output support and leaves coefficients alone. Exact width 2n ensures both sheets have equal lengths; this identity does not silently round odd widths.

In particular, by the [apex-one product inequality](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md), the test F(n,k)<=2 ceil(n/(2k)) guarantees equality under **every** simultaneous doubling of n and k. The threshold is scale-invariant. The product value on that same ray is min_{0<=j<=r} 2^j P(n,2^j k) at scale 2^r.

## Exact finite seed gives all nine rays

The exhaustive binary seed replay below gives these same values for all (2^r n,2^r k), r>=0:
```
 n  k   F   P
 7  3   3   4
13  3   5   7
13  5   3   4
13  6   3   4
14  3   6   7
14  6   3   4
15  3   7   8
15  7   3   4
21  5   5   6
```
Among all 300 seed cases 1<=k<=n<=24, only (n,3) for n=15,16,17,18 fail the simple product certificate. The 3-times-dyadic theorem covers all four and is itself invariant under this dilation. For the product values in the table, check only j with 2^j<P(n,k), since P is always at least one. For example, the 21/5 case is **exactly** five unrestricted versus six coordinate-product outputs on every simultaneous dilation, not just an upper-bound lift. These exact rays are binary unless the seed values are independently verified over a different field.

### Replay (Node, no packages)

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function prod(n,k) {
  let best=n;
  for(let s=0;s<2**Math.ceil(Math.log2(n));s++){
    let a=0,v=0;
    for(let i=0;i<n;i++){a+=((s&i)===i);v+=!(s&i);}
    if(a<=k)best=Math.min(best,v);
  } return best;
}
for(let n=1;n<=24;n++){
  const image=Array.from({length:n},(_,c)=>{
    let z=0;for(let v=0;v<n;v++)if((v&c)===c)z|=1<<v;return z;
  });
  const F=Array(n+1).fill(n);
  let m=0,y=image[0],k=1;
  for(let i=0;i<2**(n-1);i++){
    if(i){const j=31-Math.clz32(i&-i),bit=1<<j;
      k+=(m&bit)?-1:1;m^=bit;y^=image[j+1];
    } F[k]=Math.min(F[k],pop(y));
  }
  for(let k=1;k<=n;k++){
    if(k>1)F[k]=Math.min(F[k],F[k-1]);
    if(F[k]>2*Math.ceil(n/(2*k)))console.log("needs 3d",n,k);
    const p=prod(n,k);
    if(F[k]<p){
      for(let j=1;2**j<p;j++)if(2**j*prod(n,2**j*k)<p)throw [n,k,j];
      console.log("gap",n,k,F[k],p);
    }
  }
}
```

The extra information that makes the lower bound possible is which low-bit sheet carries the nonzero apex, as opposed to simply counting selected tensor factors. This is a support theorem for the local Pascal code, not a lifting theorem for consecutive-prime gaps.

## The nearly-twofold gap survives dilation too

[Lagrange's new sharp-factor family](https://github.com/eliottcassidy2000/math/blob/7ff8d99316d0e36c3d950055d2e484a5d91454e6/research/gilbreath-coordinate-product-gap-sharp-factor-two.md) gives n=2u²−u+1, k=2u−1, for powers of two u>=2, with F=u+1 and P=2u over any field. The certificate here applies: 2 ceil(n/(2k))=u+2. At amplified product budget 2^j k with 0<=j<=log₂ u, the lower width remains u², the coefficient tier is 2^j u, and the surplus times the plateau height remains u(u−1). The width is still exactly one past that plateau. Lagrange's product formula gives P(n,2^j k)=2u/2^j: both lower support and ceil((u²−u+1)/(2^j u)) equal u/2^j. For j>log₂ u, the multiplier 2^j is already at least 2u. Thus every simultaneous dilation keeps the exact pair (u+1,2u), over every field. In particular 121/15 stays nine versus sixteen at arbitrary dyadic scale. This provides two independent dyadic parameters, one to move along the sharp-ratio family and another to dilate widths and budgets without changing either support count.
