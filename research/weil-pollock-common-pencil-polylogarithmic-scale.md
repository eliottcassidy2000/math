# The common Pollock pencil needs only a polylogarithmic scale

The [single-scale six-slot pencil](https://github.com/eliottcassidy2000/abstract-structures/blob/2cc7e65208f10eb1a4293682c24b66237c24b0dd/abstract-concepts/pollock-single-scale-pencil-six-slot-composite-gluing.md) uses centers S/6+t(−3,−2,5) and works modulo M with all prime factors ≥11. Direct CRT gives 1≤t≤rad(M). In fact uniformly in the target and precision there is a valid common positive integer scale
```
 t ≪ (2+ω(M))^C
```
for an absolute C. For a sequence of moduli M and targets, every valid scale is at least (1−o(1)) log M/log log M. These are height results on the common *scale*, not on the offsets, and not a bounded-positive representation theorem.

## Upper bound: sieve the scale, then lift

For fixed target data, mark as forbidden mod p the zero scale and all scales without a regular squared-offset witness. The cited pencil bounds their count ν(p) by 10 and gives ν(p)<p everywhere, including 11, 13, 17, 19, 23, and the exceptional 53. A scale that avoids these residues has a regular witness at each prime. At that same integer scale the offsets lift through all prime powers and glue.

Write r=ω(M), take z=(K(r+2))² with fixed large K, and sieve the integers in [1,H] first using only the marked primes ≤z. For squarefree d made of those primes, CRT gives ν(d)=∏_(p|d)ν(p) bad residue classes modulo d, and the local count is Hν(d)/d+O(ν(d)). Put g(p)=ν(p)/p and V(z)=∏_(p≤z)(1−g(p)), with unmarked primes given g=0. Mertens' product estimate gives V(z)≫(log z)^(-10) and also the interval product bound
```
 ∏_(w≤p≤z)(1−g(p))^(−1) ≪ (log z/log w)^10   (2≤w≤z),
```
since log(1−g(p))^(−1)≤10/p+O(p^(-2)) for p≥29 and the finitely many smaller factors are uniformly bounded. Thus the sieve dimension is at most ten. Apply the lower-weight [fundamental lemma of the combinatorial sieve](https://pub.math.leidenuniv.nl/~evertsejh/Fundamental%20Lemma.pdf) with a sufficiently large fixed s and level D=z^s. Its main term is at least HV(z)/2. Since its weights have absolute value at most one, the total remainder is O(∑_(d≤D)10^ω(d))=O(D(1+log D)^9), by comparison with the ten-fold divisor function. With H=ceil(D²) this leaves ≫ H/(log z)^10 survivors for all large z. For the r primes exceeding z, the discarded count is at most 10r(H/z+1), which is o(H/(log z)^10) as r grows. A fixed increase of K covers the bounded cases. Hence some t≤H survives every marked prime. The proof gives a polynomial bound in r, hence also a polylogarithmic bound in M, without requiring the residue choices to be uniformly distributed across primes.

## Lower bound: two early scales can be killed per prime-square mark

Use zero first moment. At a positive unit scale t the extreme port at −3t gives
```
 N + 3tW − 144t³ = t(v²+8w²).
```
For p≡7 mod 8 the right binary form is anisotropic modulo p, since −2 is nonsquare. It cannot have valuation one. Given two distinct positive scales a,b below p, choose W,N modulo p² satisfying
```
 N+3aW−144a³ ≡ p,     N+3bW−144b³ ≡ p    (mod p²).
```
The determinant 3(a−b) is a unit, so both scales fail at that one prime-square regardless of the offsets. Choose r primes p≡7 mod 8, all bigger than 2r, and assign one to each pair (1,2),(3,4),…,(2r−1,2r). Glue these target data by CRT modulo M=∏p². Every scale in [1,2r] fails. The primes can be chosen O(r log r) by the prime number theorem in this fixed progression, and log M=(2+o(1))r log r. This yields the announced lower bound. It is a quantitative version of the [finite menu obstruction](https://github.com/eliottcassidy2000/math/blob/3906a87b6be565068ae9b112d83961557e7cea9f/research/weil-pollock-three-pinned-charts-sharp-local-menu.md); unlike that argument, each chosen prime rules out two scales at once. The exponent gap between the upper and lower bounds remains, and nothing here controls the other indices in a positive interval.
