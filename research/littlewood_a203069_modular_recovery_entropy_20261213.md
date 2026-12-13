# A203069 after a growing small-prime wheel: exact ambiguity and its size

**Result.** Give a decoder the entire A203069 permutation and the rule that an odd sum with a proper prime divisor at most (z) is composite. Do not give it any other arithmetic facts. The exact number of free bits below (X), in the resulting abstract oracle reconstruction problem, is
```
U_z(X) = #{odd s in [3,X] never tested : s has no proper prime divisor <= z}.
```
For fixed (z\ge3), this is asymptotic to `pi(X) * product_{5<=q<=z, q prime} (1-1/(q-1))`. For **any** growing (z\to\infty) with `log z = o(log X)`, it is asymptotic to
```
4 exp(-gamma) C_2 X/(log X log z),
C_2 = product_{q>2, q prime} (1-1/(q-1)^2).
```
For instance, sieving through `exp(log X/log log X)` still leaves asymptotically `4 exp(-gamma) C_2 X log log X / log^2 X` independent bits. Almost all those bits correspond to composites in the actual prime feed. The count is **not** an assertion of ambiguity between actual assignments of primality, or a lower bound for algorithms allowed arbitrary arithmetic.

## Exact ambiguity

Use [Ramanujan's transcript inverse](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md): all lower unused opposite-parity candidates were rejected and the chosen one was accepted. Changing any collection of unqueried statuses leaves all subsequent outputs unchanged, by induction on the first differing step. The wheel fixes the bits with a proper small divisor; the other unqueried bits can be assigned independently. Thus there are exactly `2^U_z(X)` assignments on this finite interval that extend to compatible feeds. The true feed on all other inputs provides a witness for each assignment.

## Locality gives a uniform approximation by shifted primes

Use the [sharp width and prime-free reset](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md). A prime is isolated if every other prime is at distance greater than 128. In its local trajectory, an isolated blocker (p=2n-1) gives (n+2,n+1,n,n+3), testing (p,p+2,p+4,p+2,p+4); the only omitted natural sum is (p+6). If the natural sum (s=2n-1) is not tested at its natural step, there must be a prime in `[s-32,s+16]`: otherwise the eight preceding steps reset the frontier and the natural step queries (s). If a prime in this interval is isolated, its nearest other prime is more than 128 away, so the local trajectory and its two surrounding natural segments determine whether (s) was skipped; moreover (s=p+6) cannot be tested elsewhere because every test of (s) is within the width-certified bounded window of steps. Conversely, a shifted isolated prime (p+6) is never tested by the same calculation. Consequently the symmetric difference between skipped sums and primes shifted by 6 lies within a bounded distance of non-isolated primes, apart from a fixed initial segment. There are `O(X/log^2 X)` such primes by the upper-bound sieve for each of the finitely many fixed gaps (e.g. [Green–Tao, (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5)), and each contributes at most a constant number of sums. Intersecting both sets with the wheel's allowed residues cannot increase the symmetric difference, so the error is uniform in (z).

Let `P(z)=product_{5<=q<=z, q prime} q`. We can therefore write
```
U_z(X) = #{p <= X : p prime, gcd(p+6,P(z))=1}
         + O(X/log^2 X + pi(z)).
```
Primes 2 and 3 and moving the endpoint by 6 cost at most a constant; the `pi(z)` correction allows (p+6) itself to be a sieving prime, not a proper divisor. For a fixed wheel, the prime number theorem in reduced progressions and CRT give the first assertion: each prime (q\ge5) rules out one of its (q-1) reduced classes.

## Growing wheel

For squarefree (d\mid P(z)), the shifted-prime sequence has local density (g(d)=1/\varphi(d)) since it samples the reduced class (-6\bmod d); its total is `pi(X)`. The sieve has dimension one: the Euler factors are compared with ((1-1/q)) by the absolutely convergent factors `1-1/(q-1)^2`. Put (D=X^{1/3}). [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313) bounds the sum of the absolute progression remainders up to (D) by `O_A(X/log^A X)` for any fixed (A). The [fundamental lemma of the sieve (Fouvry–Iwaniec, p. 139)](https://people.math.ethz.ch/~kowalski/fouvry-iwaniec-on-a-theorem.pdf#page=5) now sandwiches the count between two expressions with common main term `pi(X) * V(z) * (1+o(1))`, with `V(z)=product_{5<=q<=z}(1-g(q))`. Here the fundamental-lemma parameter `log D/log z` tends to infinity. Mertens' product theorem gives `V(z) ~ 4 exp(-gamma) C_2/log z`: deleting 2 and 3 from Mertens' product multiplies it by 3, and deleting 3 from the twin-prime product multiplies that product by 4/3. The cluster error is relative `O(log z/log X)=o(1)`, and `pi(z)\le z=X^o(1)` is negligible. Finally, a missed actual prime outside the cluster exception would have to be (p+6) with (p) prime. This is already (O(X/\log^2 X)) by the same upper-bound sieve. Thus the real hidden prime count is lower order than the growing-wheel ambiguity count; no Hardy–Littlewood lower bound is assumed.

The separation is useful for the matrix dictionary: A203069 loses coordinates *before* taking the observation, and its inverse fibre is a coordinate cube. Rectangle parity in the seam instead observes only a linear combination, so its lost coordinates may be correlated. Counting parity cancellations cannot in general be replaced by counting unread coordinates.

## Finite check, X = 1,000,000

Wheel ceiling | unread, allowed | shifted primes, allowed | unread actual primes | symmetric difference
---|---:|---:|---:|---:
3 | 52228 | 78496 | 11644 | 26832
7 | 34665 | 49115 | 11644 | 14972
31 | 22788 | 31906 | 11644 | 9434
97 | 17939 | 25075 | 11644 | 7396
997 | 11644 | 16386 | 11644 | 4918

Replay: sieve primality, maintain one least-unused pointer for each parity, and tag each queried sum up to step `floor((X+17)/2)`; later steps cannot query (s\le X) by the width certificate. Mark (s) disallowed in the wheel by striking multiples (2q,3q,\ldots) of each odd prime (q\le z), not (q) itself. The final line deliberately lies near (\sqrt X), outside the growing-wheel asymptotic's scope; there every composite below (X) has a proper divisor at most 997 (the next prime exceeds (\sqrt X)).
