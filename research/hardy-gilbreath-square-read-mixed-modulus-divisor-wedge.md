# First square-read collision: the mixed-modulus divisor wedge

Extend the [prime-power fold precision result](https://github.com/eliottcassidy2000/math/blob/60fe42bf89d9fddbd181ff8effa60470f79cd2e7/research/gilbreath-bounded-square-only-exact-precision.md) to arbitrary moduli and simultaneous reads. We observe the square of a nonnegative height x, not its sign. For a list of moduli, use their least common multiple M: equality of the full report is exactly equality of the squares modulo M.

Define \(S(N)=\min_{d\mid N}(d+N/d)\). Let T(M) be the smallest upper height y appearing in a colliding pair 0≤x<y, and let T_odd(M) impose that both heights are odd. Then
```
T(M) = S(M)/2                       if M is odd;
T(M) = S(M/gcd(M,4))                if M is even.

T_odd(2^e m) = min_{d|m} [d + 2^max(1,e−2) m/d],   m odd.
```
Knowing a finite height fence H gives uniform recovery on 0≤x<H exactly when H≤T(M); for odd-only heights replace T by T_odd. Knowing that a nonzero height has exact dyadic valuation t gives the scaled cutoff `2^t T_odd(M/gcd(M,2^(2t)))`. **The first colliding pair in each of these models is unique.**

## Proof

For a pair write a=y−x,b=y+x; the test is M|ab, a≤b, and a,b have the same parity. If M is odd and a,b are odd, d=gcd(a,M) gives coordinate lower bounds (d,M/d) on (a,b). Every odd divisor pair attains the corresponding cost (a+b)/2. If instead a,b are even, pass to (a/2,b/2), with product again divisible by M. The same coordinate lower bounds there give height ≥S(M), so that parity cannot tie the optimum. If M is even, a,b must be even. Writing A=a/2,B=b/2 removes exactly gcd(M,4) from the product modulus; y=A+B. There is no further restriction for all heights, and the divisor pair of the residual modulus is sharp.

If heights must both be odd, A and B instead have opposite parity. Name the odd factor first, and write M=2^e m with m odd. The odd factor is at least d=gcd(A,m); the even factor is at least C m/d where C=2^max(1,e−2). These bounds are attained, and the smaller height is the positive absolute difference of the two factors. The scaling formula follows by writing x=2^t u for odd u. In the unrestricted case a pair minimizing d+N/d is unique up to order: it is the divisor closest to sqrt(N) on the lower shore and its partner. In the odd case equality for two different odd d would imply their product is C m, which is even, so the minimizing d is unique as well. In each case strict increase of either coordinate increases height, so no other pair ties.

In multiplication-table terms this is the first line of constant sum that hits the appropriate factor pair. The modulus is unchanged by exchanging the factors in the unrestricted wedge, but the odd-height model requires a named parity shore. For odd M the cutoff even determines a factor pair: the roots of z²−2T(M)z+M are the two closest divisors. That's a numerical equivalence, not an efficient new factoring algorithm.

## Small anchors

| M | first pair, all heights | first pair, odd heights |
|---:|---:|---:|
| 7 | 3,4 | 5,9 |
| 8 | 1,3 | 1,3 |
| 15 | 1,4 | 1,11 |
| 16 | 0,4 | 3,5 |
| 17 | 8,9 | 15,19 |
| 21 | 2,5 | 1,13 |
| 24 | 1,5 | 1,5 |
| 105 | 4,11 | 1,29 |
| 120 | 1,11 | 1,11 |
| 210 | 8,22 | 1,29 |

Thus 21 and 24 have the same unrestricted cutoff but need different witnesses; the parity shore distinguishes them. The 8,9 witness at modulus 17 shares the square-sum labels from the archive, but its proof here is the sum congruence 8+9=17. This does not imply a structural equivalence with the square-sum graph. For 105 vs 210 the single additional parity read doubles the unrestricted first-collision height from 11 to 22, but cannot improve the odd-only cutoff of 29.

Replay, checked for all M through 400, both domains:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const divisors=(m)=>Array.from({length:m},(_,i)=>i+1).filter(d=>m%d===0);
const sum=(m)=>Math.min(...divisors(m).map(d=>d+m/d));
for(let M=1;M<=400;M++) {
  let e=0, m=M;
  while(m%2===0){e++;m/=2;}
  const limits=[e?sum(M/gcd(M,4)):sum(M)/2,
    Math.min(...divisors(m).map(d=>d+2**Math.max(1,e-2)*m/d))];
  for(let odd=0;odd<=1;odd++) {
    const seen=new Map();
    for(let x=odd;;x+=1+odd) {
      const r=x*x%M;
      if(seen.has(r)){if(x!==limits[odd])throw Error(M);break;}
      seen.set(r,x);
    }
  }
}
```

This separates the [inverse strip's winning-parent bit](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/gilbreath-inverse-strip-two-mirror-boxes.md) from the height precision, and uses the parity-bookkeeping principle of the [guarded Ferrers decimal model](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md). CRT here is honest gluing across modular square reports, but supplies neither a consecutive-prime height bound nor Gilbreath's leading-one statement.
