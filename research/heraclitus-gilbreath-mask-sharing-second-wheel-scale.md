# Triple sharing approaches its limit from above on the length-24 wheel

Start from [Euler's exact named multiplicity law](https://github.com/eliottcassidy2000/math/blob/c15c74074d9ec8909e3ea9f95ab15818f7f49f9d/research/euler-gilbreath-mask-multiplicity-law.md), and introduce the measured wheel coordinate

    x(Y)=product_(384<p<=Y) (1−1/p).

The probability of exactly three survivors *conditional on sharing* is

    0.019809300306... + b x(Y) + O(x(Y)^2),     b>0  (approximately 0.362).

In particular the wheel limit is approached from above, without assuming any rate in Mertens' theorem. The leading correction is not an additional 29-site correlation: it comes from the next, 30-site layer, which provides both more triples and a negative correction to the number of shared phases.

## Exact polynomial expansion in the measured coordinate

Let D_(s,j) be the signed coefficient of union size s in the multiplicity inversion; it incorporates the small-prime factors through 384. Divide by A=D_(28,1), the word-tagged total at this cutoff. For size s the remaining factor relative to a named single mask is

    R_s(Y) = product_(384<p<=Y) [1−(s−28)/(p−28)]
           = k_s x(Y)^(s−28) (1+O_s(1/Y)),
    k_s = product_(p>384) [1−(s−28)/(p−28)]/(1−1/p)^(s−28).

All factors are positive because the diameter bound places all distinct sites at distinct residues above 384, and s≤385. The log of an Euler factor is O_s(p^−2) as p→∞. Summing over integers above Y bounds the tail by O_s(1/Y), so this is stronger than an asymptotic in an unmeasured log coordinate. For each j the sum of (D_(s,j)/A) k_s x^(s−28) over the *finite* catalog gives its full polynomial relative to word-tagged counts, up to O(x/Y) globally. Ratios of surviving-phase observables are obtained by division of these polynomials, with the common power of x canceled first.

For the triple numerator and shared denominator both first powers are 1. Write a=D_(29,3)/A, B=sum_(j≥2) D_(29,j)/A, a'=D_(30,3)/A, and B'=sum_(j≥2) D_(30,j)/A. Then the exact linear coefficient is

    b = (k_30/k_29) (a' B−a B')/B².

The signed coefficients at size 30 are approximately −0.312740864, 0.145205777, 0.003083756 for j=2,3,4 respectively, and zero for j≥5. Thus B'<0 and a'>0, while a,B>0, proving strict positivity purely by small-prime integer counts. A 30-site term can subtract double survival because names that already shared at size 29 are now counted as triples or quadruples. Dividing by the shared denominator exposes that correction.

## Replay

Use the [published 40 rows](https://github.com/eliottcassidy2000/math/blob/be3ad34b4f667692977cb66ee007a0e0e83aec4f/research/euler-gilbreath-cap-nine-length24-mask-sieve-through-ten-quadrillion.md) and build `St` and `primes` exactly as in the [first phase-count note](https://github.com/eliottcassidy2000/math/blob/1a306e444de0c8f83bcb787d0a0ab855583fcf6c/research/gilbreath-length24-wheel-compression-exact-phase-law.md). Then:

```js
const P=primes(384), D=Array.from({length:31},()=>Array(10).fill(0n));
function C(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
for(const L of St)for(const [r,A] of L)if(A.length<=30){
  const W=P.reduce((v,p)=>v*BigInt(p-new Set(A.map(n=>n%p)).size),1n);
  for(let j=1;j<=r;j++)D[A.length][j]+=((r-j)%2?-1n:1n)*C(r,j)*W;
}
const shared=s=>D[s].slice(2).reduce((a,b)=>a+b,0n);
if (!(D[29][3]>0n && shared(29)>0n && D[30][3]>0n && shared(30)<0n))
  throw Error("correction sign");
if (!(D[30][4]>0n && D[30].slice(5).every(x=>x===0n)))
  throw Error("second layer profile");
console.log(D[30].slice(2).map(x=>Number(x)/Number(D[28][1])));
```

The asymptotic is a statement about modular candidate phases in this exact finite catalog, not about actual prime runs.
