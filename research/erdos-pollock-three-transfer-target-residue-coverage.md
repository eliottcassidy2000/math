# No target congruence obstruction at the three-prime Pollock bank

The [three-transfer certificate](https://github.com/eliottcassidy2000/math/blob/642c868891a94168ea01cf717b684a08af1ed905/research/erdos-pollock-three-split-transfers-through-109-over-4.md) uses M=7·13·127. Fix any k≥1. **Every residue class modulo M^k contains a genuine sum of five distinct nonzero tetrahedral numbers in the split-center chart, and the quartet can have the same fixed norm Q=4M^k for all these classes.** The center a can be chosen coprime to M. This is local coverage of target classes by actual examples, not a representation of each individual target.

Write T(n)=(n³−n)/6 for the shifted tetrahedral polynomial and F(a)=(28a³−4a)/3. The sum at the quartet (a+x,a−x,3a+y,3a−y) plus singleton n is exactly T(n)+F(a)+aQ. Thus at a prime p dividing M it suffices to solve T(n)+F(a)=N mod p^k with a a unit. At p=7 the center derivative (84a²−4)/3 never vanishes. At p=13 it never vanishes either (21 is a nonsquare mod 13), and at p=127 the singleton derivative (3n²−1)/6 never vanishes (3 is a nonsquare mod 127). Consequently every base solution lifts with exactly p successors at each level: choose the new digit of the other variable freely and solve linearly for the new digit of the variable whose derivative is a unit.

For each residue N, the following integer replay counts the base solutions. The minima are **4, 9, 106** and the maxima **7, 17, 148**, in the order 7,13,127. So at least 3816 M^(k−1) pairs of center and singleton residues modulo M^k work for every N. This count keeps the two labels rather than identifying equal polynomial images.

```js
const expected = [[4,7],[9,17],[106,148]];
for (const [i,p] of [7,13,127].entries()) {
  const mod = n => (n%p+p)%p, c=Array(p).fill(0);
  for(let a=1;a<p;a++) for(let n=0;n<p;n++) {
    if(!mod(84*a*a-4) && !mod(3*n*n-1)) throw Error("singular");
    c[mod(56*a*a*a-8*a+n*n*n-n)]++;
  }
  if(String([Math.min(...c),Math.max(...c)])!==String(expected[i]))
    throw Error(p);
}
```

Finally take z to be the kth power of the product of the three specified Eisenstein generators from the transfer certificate. It has norm M^k; write it as (x+y√−3)/2. The exponents of conjugate factors differ, so z is neither real nor purely imaginary (otherwise z and its conjugate would be associates); in particular x,y are both nonzero. After CRT on the two variables, choose the positive representative a large compared to |x|+|y|, and then n larger than all four shifted quartet indices. The quartet indices are ≥2 and pairwise distinct, and so is n. The congruence and Q remain unchanged, and Q/a² can be made arbitrarily small. Choosing the first a above 2+|x|+|y| and then the first n above the quartet in their residue classes produces a representative target of size O(M^(3k)) in every class. This separates the genuinely open global height-and-value coverage from the unramified target-congruence check at these three primes.
