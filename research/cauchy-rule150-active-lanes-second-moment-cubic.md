# Rule 150 active-lane variance has a different exponential rate from its mean

Let M(n) be the [nonconstant-lane count](https://github.com/eliottcassidy2000/abstract-structures/blob/d72bbc463b3b95539398fc6825126d8f86154161/abstract-concepts/rule150-fixed-column-activity-fibonacci-covariance.md) for the public Rule 150 singleton viewed at distance n. The [exact first moment](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) over 0≤n<2^k is (F_(k+2)−1)/2. The second moment is not just that scale squared: for uniform dyadic n it grows as a positive constant times (λ/2)^k, where

    λ = 5.350261741... is the largest root of λ³−6λ²−4λ+40=0.

Thus the squared coefficient of variation grows exponentially at base λ/(3+√5)=1.021809068…, albeit slowly. The same dispersion laws apply after multiplying by the common one-lane high-spectrum power or the block-aligned mismatch coefficient.

## The four quadratic counters

Set (a,b,j)=(M(n),M(n+1),wt(F_n(1+z)+F_(n+1)(1+z))) with the Fibonacci polynomials over F₂. The same duplication identity as in the first-moment proof gives the two child triples

    0: (2a,j,a+b);     1: (j,2b,a+b).

At dyadic depth k sum the four polynomials (a²+b², ab, (a+b)j, j²), naming their totals (A,B,C,D). The child maps close on these four without cross-lane independence assumptions:

    (A',B',C',D') = (4A+2D, 2C, 2A+4B+2C, 2A+4B).

Start at (1,0,1,1) from n=0. Since M(0)=0 and M(2^k)=2^k, the exact unnormalized second moment is (A−4^k)/2. Its first values are 0,1,6,44,264,1584,9056,51136. The matrix is nonnegative and primitive, with characteristic polynomial x(x³−6x²−4x+40), hence Perron–Frobenius supplies a strictly positive leading constant. The cubic is negative at x=3+√5 (where it equals 40−8x), giving λ>3+√5. Subtracting the square of the mean therefore does not change the leading second-moment scale.

The same maps generate all integer moments: at order r close on homogeneous degree-r polynomials in a,b,j symmetric under a↔b; adding the two child pullbacks preserves that subspace. The quadratic case above illustrates why keeping only M(n) erases the variance information.

## Exact arithmetic replay against independent polynomial weights

```js
const P=[0n,1n];
while(P.length<=4096)P.push(P.at(-1)^(P.at(-1)<<1n)^P.at(-2));
function wt(x){let a=0n;while(x){x&=x-1n;a++;}return a;}
let A=1n,B=0n,C=1n,D=1n;
for(let k=0;k<=12;k++){
 let s=0n;for(let i=0;i<2**k;i++)s+=wt(P[i])**2n;
 if(2n*s!==A-4n**BigInt(k))throw Error(k);
 [A,B,C,D]=[4n*A+2n*D,2n*C,2n*A+4n*B+2n*C,2n*A+4n*B];
}
```

These are public additive fixed-column magnitudes, not estimates for the nonlinear Rule 30 center.
