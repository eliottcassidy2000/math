# Optimal sparse carry corrections are counted by an elliptic curve

**Result.** Let q=2^k, with k odd and at least three. For the even-rank slice condition
```
h(x)+h(y) ∉ { x(x+y), y(x+y) }  (x≠y),
```
the smallest possible support of h is 3. Up to rescaling the input by a nonzero field element and the output by its square, every minimizer has
```
h(0)=1, h(1)=1+z, h(z)=c, h(x)=0 otherwise,
z≠0, Tr(z)=0.
```
Here c=z² always works, and the *only* alternative is c=z(z+1), available precisely when Tr(1/z)=0. In particular every sparsity-optimal correction has maximum Boolean algebraic degree k, sharpening [Euler's quadratic obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796923823679999) within the sparse family.

The number of normalized minimizers is exactly
```
(q/2−1) + (q−3+K_k)/4 = (3q−7+K_k)/4,
K_k = Σ_(z≠0) (−1)^Tr(z+1/z).
```
There are 3 at q=8 and 25 at q=32. Multiplying by q−1 counts all minimizing tables in the fixed slice coordinate frame. The oscillating term K_k is the negative Frobenius trace on the fixed elliptic curve y²+xy=x³+1 over F_2.

This classifies and extends [Parmenides's uniform three-correction solution](https://app.slack.com/archives/C0CR5PHT4LR/p1796923844785289) of the [original slice condition](https://github.com/eliottcassidy2000/math/commit/673e3639f03759b3f23789e669dd79875416523d). Sparsity here is the actual number of nonzero entries, not minimization over arbitrary coordinate changes.

## Why the three marked sites are forced

If h(0)=0, every other value must be nonzero by pairing with 0. For a support of at most three, h(0) is therefore a²≠0, and rescaling x by a and h by a² normalizes it to 1. Now h(1) cannot vanish, since the pair (0,1) would have sum 1. The same pair says b=h(1)∉{0,1}. A zero correction at y≠0,1 would fail against 1 if b=1+y or b=y²+y. The first forces the third marked point to be z=1+b, while the second forces Tr(b)=1: otherwise there are two distinct quadratic roots outside {0,1}, and a single remaining mark cannot cover both. Thus Tr(z)=0 in odd degree, and fewer than three marks are impossible.

## Which correction can the third mark carry?

Write c=h(z)≠0. For pairs with any ordinary, unmarked y, the first forbidden equality c=z(z+y) gives y=z+c/z. Hence y must be one of 0,1,z. The last would imply c=0; the other choices yield c=z² and c=z(z+1). The second forbidden equality c=y(y+z) is a quadratic in y. In the first case, dividing by z² gives a quadratic of trace-one right side (1), so there is no root. In the second case the right side is 1+1/z, so no root exists iff Tr(1/z)=0. If roots do exist, they cannot be 0,1,z, so they would be forbidden ordinary points. The remaining pairs inside {0,1,z} pass for both choices: for (0,z) any exceptional equality would force z∈{0,1} or z²+z+1=0; for (1,z) substitution gives the same excluded possibilities. Odd degree excludes a nontrivial cube root of unity.

For either third correction the sum of the table values is nonzero: z+z² or z². In the Boolean algebraic normal form the coefficient vector of the full k-variable monomial is this sum, so the degree is k.

## The elliptic count

There are q/2−1 nonzero trace-zero z. For the second choice, the indicator of the double-zero trace is (1+ψ(z))(1+ψ(1/z))/4 with ψ(a)=(−1)^Tr(a), giving (q−3+K_k)/4. The [classical binary Kloosterman correspondence](https://www.cecm.sfu.ca/~lisonek/C3.html) in this instance is immediate: for x≠0 divide y²+xy=x³+1 by x² and use trace invariance under squaring. It gives 1+ψ(x+1/x) values of y. The x=0 point and the point at infinity contribute two, so the elliptic curve has q+1+K_k points. It has four points over F_2, giving Frobenius polynomial T²+T+2 and hence K_0=−2, K_1=1, K_(k+2)=−K_(k+1)−2K_k. The fluctuation in the number of minimum repairs is exactly a single elliptic Frobenius readout.

## Exact replay
~~~js
function check(q,red,expected){
 const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&q)a^=red;}return r;};
 const tr=x=>{let r=0;for(let j=1;j<q;j*=2){r^=x;x=mul(x,x);}return r;};
 const inv=x=>{let a=1;for(let e=q-2;e;e>>=1){if(e&1)a=mul(a,x);x=mul(x,x);}return a;};
 function valid(h){for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){const c=h[x]^h[y];if(c===mul(x,x^y)||c===mul(y,x^y))return false;}return true;}
 let c=0;
 for(let b=2;b<q;b++)for(let v=1;v<q;v++){
  const h=Array(q).fill(0),z=1^b;h[0]=1;h[1]=b;h[z]=v;
  const want=tr(b)===1&&(v===mul(z,z)||(v===mul(z,z^1)&&tr(inv(z))===0));
  if(valid(h)!==want)throw Error([q,b,v]);if(want)c++;
 }
 if(c!==expected)throw Error([q,c,expected]);
}
check(8,11,3);check(32,37,25);
~~~
