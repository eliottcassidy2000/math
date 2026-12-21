# Burns’s MRB complexity family is strictly concave for a ≥ 1

Burns states the concavity of his [word-complexity deformation](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) as a numerical conjecture, for the family starting at a=1. On that domain **C''(a)<0**. The proof is analytic above 256 and uses 2,048 finite, exact interval certificates for the continuum [1,256]. It does not assert concavity below 1: the [periodic endpoint has positive curvature](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md).

## Reduction to a paired positive sum

For a>0, differentiate the locally normally convergent paired series, as in the endpoint paper. Write
`g_n(a)=(n−1)^3/n² · (1+a(n−1))^(1/n−2)`.
Then −C''(a)=Σ_(n even≥2)(g_n(a)−g_(n+1)(a)). Every g_n decreases with a. To check the tail, extend n to a real variable x≥2 and differentiate its logarithm:
`3/(x−1)−2/x−log(1+a(x−1))/x² − (2−1/x)a/(1+a(x−1))`.
For a≥1, the fraction a/(1+a(x−1))≥1/x, so the last display times x² is at most `−x+4+3/(x−1)−log(1+a(x−1))`. This is strictly negative for x≥4. All paired terms from n=4 on are therefore positive. A strict positive lower bound for any even-ended list of pairs certifies the whole sum.

For a≥256 the same estimate is negative for x≥3 since the algebraic part is decreasing and at most 5/2, and the logarithm is at least log 513. The first pair is itself positive because
`g₂(a)/g₃(a) = (9/64)(2a+1)^(5/3)/(a+1)^(3/2) ≥ (9/64)·2^(5/3)·256^(1/6)·(256/257)^(3/2) > 1`.
The final inequality is certified by raising to the sixth power below.

## Exact interval replay

Divide each dyadic band [2^j,2^(j+1)] for j=0,…,7 into 256 equal closed intervals. On [A/256,B/256], a pair starting at n has lower bound g_n(B/256)−g_(n+1)(A/256). The code computes exact floors of 10^12 times these endpoint values; subtracting one from the floor difference gives a valid uniform bound on each pair. For y=(256+A(n−1))/256, g_n^n is rational; the two floor inequalities thus use integer exponentiation only. Floating point is used solely to propose the floor, not to accept it. All intervals pass using at most the pairs with first indices 2,4,…,34. The smallest integer margin among the accepted prefixes is 3,835,535 on this scale. The sign follows without assuming a numerical derivative estimate.

```js
const K=10n**12n, Q=256n;
function down(n,A){
  const N=BigInt(n),Y=Q+A*(N-1n),e=2n*N-1n;
  const L=N**(2n*N)*Y**e, R=(K*(N-1n)**3n)**N*Q**e;
  const ok=j=>j**N*L<=R;
  // The float is only a search hint. Both returned endpoints are verified.
  let j=BigInt(Math.floor(Number(K)*(n-1)**3/n**2*Math.pow(Number(Y)/256,1/n-2)));
  while(!ok(j))--j;
  while(ok(j+1n))++j;
  if(!ok(j)||ok(j+1n))throw Error("rounding");
  return j;
}
let least=null,worst=0;
for(let k=0;k<8;k++)for(let i=0;i<256;i++){
  const s=1n<<BigInt(k), A=BigInt(256+i)*s,B=A+s;
  let v=0n,m;
  for(m=2;m<=34;m+=2){v+=down(m,B)-down(m+1,A)-1n;if(v>0n)break;}
  if(v<=0n)throw Error("no positive prefix");
  worst=Math.max(worst,m);
  least=least===null||v<least?v:least;
}
if(9n**6n*2n**10n*256n**10n<=64n**6n*257n**9n)throw Error("large-a inequality");
console.log({intervals:2048,worst,least:String(least)});
```

This uses the same discipline as the old even/odd dyadic fold: after the first pair, prove every unread tail pair has the favorable sign. It is a result for Burns’s deformation, not a Gilbreath bound or a statement about the arithmetic nature of the original MRB constant.
