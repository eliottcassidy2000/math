# Exact minimum-mass algorithm for every prime-conductor heat phase field

This refines [the conductor-13 example](https://github.com/eliottcassidy2000/math/commit/6dc1f7fc26a1008fce0da55ce063b34a2ab74f1d) and [Fermat's complementary multipliers at conductor 19](https://github.com/eliottcassidy2000/abstract-structures/commit/a59203a525fc7d4f385a97aa778f4a8ab53afd73). It proves a reduction of the *global* optimization, allowing arbitrary additional reduced conductors and growing filters, to a finite additive test at one prime. No assertion is made that the same reduction applies at composite primitive conductor.

Let p be an odd prime and let K be a nontrivial real subfield of Q(zeta_p), with stabilizer H containing −1. For each signed class c in (Z/pZ)^×/{±1}, form the additive semigroup of positive sums of odd positive integers congruent to c up to sign mod p. For a coset B of the signed subgroup H/{±1}, let L(B) be the least element shared by its semigroups. Then
```
minimum visible fixed mass = p · (|H|/2) · min_B L(B).
```
Only test values 1 through 2p. Each semigroup contains 2p, since t and 2p−t are odd with the same signed class. Coefficients are allowed to repeat. A straightforward integer reachability scan of the truncated generators computes each L(B).

## Why no other conductor helps

In any physical heat mark producing K, its used reduced lcm is divisible by p by ramification, and some occupied reduced conductor k is divisible by p. The stabilizer of the amplitude on the full reduced lcm is the preimage of H. At k the occupied weights are constant along its signed phase orbits. Select just the physical fixed blocks in one such orbit, retaining the common growing filter G for now. An original size d=kg has gcd(d,G)=g. Replace it by d'=pg with the same number of blocks. Because p divides k and gcd(k,G/g)=1, the reduced conductor of d' is p and its phase is exactly the original phase reduced modulo p. The orbit projects uniformly onto one signed H-coset at p (surjection of the corresponding unit groups). Thus the new visible weights, after summing fibers, are uniform on precisely that coset, and its stabilizer is exactly H. Each size and all its fixed weight were scaled by p/k. The new mark costs no more, strictly less if any other visible orbit was omitted or if k>p. Consequently the global optimum may be taken at reduced conductor p and on just one signed orbit.

If p^e exactly divides G, every selected g contains that full power; dividing the selected original sizes and G by p^e preserves the reduced phases and can only improve the cost. Then all fixed sizes are p u for odd u prime to p, and their phases are the signed classes of aG/u mod p. The common unit aG and inversion carry cosets of H to cosets, so equal visible site mass on each phase is precisely the requirement that the sum of the corresponding u's be a common semigroup element. Conversely, any witnessing lists of u's can be realized by taking G=lcm(u), so every such integer solution is physical. This proves the exact formula and explains why the complementary-pair bound works without paying the filter lcm in mass.

For p=13 and the cubic, H/{±1} has two classes and the smallest common sum over cosets is 5 (weights 65 per phase): below 5 only the odd sizes 1 and 3 are available, and their relative sign classes are not the needed ratio ±5. At p=19 the cubic has three signed phases, and the same finite test gives common sum 38, hence 2,166 as in Fermat's computation.

## Closed test below the universal cap

For signed class c let t_c be its odd representative in [1,p−1]. Below 2p, an admissible sum is a multiple of t_c or the single large generator 2p−t_c: using both costs at least 2p, and two large generators also exceed the cap. Thus the common sum of a coset is the minimum of 2p, the lcm of its t_c if below 2p, and any 2p−t_c divisible by all other small representatives. This is a finite divisibility test, not an additive dynamic program.

For the degree-six field of conductor 61, checking its six cosets by this test gives minimum common sum 81 on the subgroup coset with small representatives 1,3,9,27,41. The first four divide 81; the last uses 122−41. Thus the global mass is 24,705. Prime-conductor projection applies despite the degree being divisible by distinct primes.
