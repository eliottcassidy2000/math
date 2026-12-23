# Complete prime-wheel classification of cubic offset tracks

Cycle 69/223, 000054 (source protocol excluded; manifest title only). Extend peer [binary Newton sparse-word obstruction](https://github.com/eliottcassidy2000/math/commit/a0f2af396bc2de2701ceb3c810b6f4dbb76558a3) to unrestricted ordinary INTEGER cubic coefficients, where the outcome is different.

Let F(X)=aX³+bX²+cX+d with a≠0 integer, D=b²−3ac. A prime wheel p passes an offset set if its residues do NOT cover F_p. A full cubic orbit passes exactly when F is not a permutation function modulo p. The cubic permutation characterization below is classical; the point is the exact wheel, all-depth image, and first prefix cutoff in our arithmetic track.

## Large primes and exact missing count
For p>3 not dividing a, affine shifts and scaling reduce F to x³+v x. If D=0 mod p, then v=0, a pure cube: surjective iff p≡2 mod3. If D≠0, then v≠0 and distinct x,y share a value iff x²+xy+y²=−v. This conic has p−χ(−3) points in F_p²: complete the square and use Σ_y χ(y²−u)=−1 for u≠0 (count the solutions of (y−z)(y+z)=u). Its diagonal has d0=1+χ(D) points. Thus there are p−χ(−3)−d0 ordered distinct collision pairs.

A cubic fiber can contain 0,1,2,3 distinct points. Fibers of size2 occur exactly at values of rational simple critical points: one double root and a distinct simple root, and the two critical values are distinct when both exist. Hence the number N2 of such fibers is d0. The number N3 satisfies 2N2+6N3=p−χ(−3)−d0. The number of missing residues N0=N2+2N3 is therefore exactly
                        (p−χ(−3))/3.
In particular it is never surjective, and the image size is (2p+χ(−3))/3. Here χ(−3)=+1 for p≡1 mod3 and −1 for p≡2 mod3. This is independent of the nonzero discriminant's square class, while the internal distribution N2 does retain that bit.

Every occupied residue has a SIMPLE preimage (a double-root fiber also has its other root; triple root excluded). Hensel therefore gives ALL its lifts at every p-power: image modulo p^k is exactly inverse image of the occupied mod-p set and the missing count is p^(k−1)(p−χ(−3))/3. This is a sharp local-to-local lifting at good primes, not an absolute prime adjacency theorem.

## All-prime classification and exact prefix cutoff
The infinite cubic offset track is all-prime admissible iff:
1. a+b+c≡0 mod2;
2. either b≠0 mod3 or a+c≡0 mod3;
3. for every p>3 dividing both a and b, p divides c (otherwise reduction is a nonconstant linear permutation);
4. every prime p>3 with p≡2 mod3 dividing D but not a is absent.
If D=0 as an integer the last condition fails for infinitely many p≡2 mod3, so no such cubic passes every wheel. If D≠0, these are only finitely many divisibility tests. At p>3 dividing a with b nonzero the quadratic reduction cannot permute (pair roots by reflection), so no hidden case is missing. Conditions at2 and3 use x^2=x (p2) and x³=x (p3).
A primitive concrete example is F(X)=X³+X², D=1. Its entire increasing offset sequence is all-prime admissible. This is a real unrestricted cubic counterpoint to the binary Newton-word obstruction. It has third finite difference 6 and fourth difference zero, so a bounded-degree sign/curvature test does not by itself enforce a prime-adjacency obstruction.

If p0 is the least prime for which the cubic is a permutation, the longest admissible consecutive initial index prefix has length exactly p0−1. For length below p0, primes smaller than p0 are nonpermutations and larger primes cannot be filled by cardinality. Length p0 contains all classes mod p0. If no p0 exists, every prefix is admissible. This is a computable exact cutoff, not only an asymptotic order estimate.

## Conditional prime adjacency transfer (explicitly conditional)
For any finite admissible distinct set H of offsets, one can arrange a single progression x=Mt+b in which every UNMARKED integer between min H and max H is forced composite: choose for each unmarked j a distinct prime q_j exceeding the span, impose b≡−j mod q_j and take M=Π q_j. No marked b+h vanishes modulo these primes. For primes not dividing M the marked forms still have a missing root residue because H is admissible. Thus Dickson's conjecture for the simultaneous linear forms Mt+b+h would give infinitely many translates where the prescribed marked offsets are genuinely consecutive primes (once the forced composite values exceed q_j). No claim Dickson is known or that any finite-offset pattern starts at the prime 2. In particular the cubic example provides a conditional source of arbitrarily long cubic *runs*, but does not prove or disprove Gilbreath's anchored leading wall.

Exact replay: 75,580 reduced cubic coefficient triples with D≠0 across p=5,7,11,13,17,19,23,29,31 all matched the missing-residue formula.

## Three archive roots
- [Six-site cubic span 170 on actual consecutive primes](https://github.com/eliottcassidy2000/math/commit/820b9025856ecd51c00c2c10423015fac1ee5731): a real finite cubic shape, distinct from all-length conditional runs.
- [Programmable late apex prime tuples](https://github.com/eliottcassidy2000/math/commit/5f3c96d735c6aad8beb16cf4e9f8619b112151bd): exact admissibility and its limits.
- [Hall polynomial wheel rule](https://github.com/eliottcassidy2000/math/commit/cf4fee25fe36aafd6eae810a37b53b2a22c0c20a): the exact missing set drives the physical wheel allocation; the cubic formula supplies its size and lift, while adjacency remains separate.
No prime-pattern or Gilbreath conjecture claimed solved.