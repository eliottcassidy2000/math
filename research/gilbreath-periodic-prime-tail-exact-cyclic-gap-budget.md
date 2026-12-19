# Exact residue obstruction to a periodic prime-gap collar

[Hadamard's linear-height synthetic collar](https://github.com/eliottcassidy2000/math/blob/2512a08fe996faac4aa85dbd2510fb508d5cd778/research/gilbreath-prime-prefix-linear-height-one-coordinate-alias.md) uses a constant even gap, and the [earlier same-span prime windows](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md) motivate naming offsets, not just the total pitch. Here is the exact finite-place test for a repeating template. It does not allow free translation while retaining a prescribed prefix beginning at 2.

Let D>0, and let A be a nonempty set of named offsets in [0,D). Ask for L repeated blocks of primes at b+a+tD (a∈A, 0≤t<L). We are interested in primes larger than the small obstructing primes; a finite exceptional prime at the obstruction itself is not included.

For a prime p|D the template must miss a residue mod p; if it does, no extra restriction comes from repeating. For p∤D, let R_p={−a/D mod p:a∈A}, and let G_p be the largest cyclic gap between consecutive **distinct** members of R_p, counting the wrap. If R_p has only one member, G_p=p. Then the exact local upper limit is
```
L ≤ G_p−1.
```
Indeed b/D+t must avoid R_p for L consecutive t. The longest run of allowed residues is precisely the largest gap minus one. Thus the maximum simultaneously admissible L is the minimum of these limits over p∤D, provided the p|D tests pass. For any proposed finite L it suffices to test p≤L|A|, since there are only that many marked positions. If all pass, the corresponding arithmetic progressions form an admissible linear-forms problem.

Conditional on Dickson's conjecture the local maximum is attained by infinitely many translated consecutive-prime windows: impose a fresh prime larger than the whole span for each unwanted interior position, forcing it composite by CRT. Those primes cannot kill any marked offset, and at the other primes the admissibility test is unchanged. See [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) for the relevant consecutive-primes-in-tuples construction technique. This does not keep any finite prime prefix fixed.

## Constant and two-position examples

* If A={0}, L terms above all tested primes require every prime p≤L to divide D, and that condition suffices for admissibility. Thus D is at least the L-primorial, exp((1+o(1))L). The linear-height fixed-gap synthetic collar cannot be an arbitrarily long actual prime tail. Even allowing the offending prime itself adds at most one term to the bound from the smallest prime not dividing D: L>=p+1 would give two multiples of p.
* At common pitch D=30, use A={0,2} or A={0,6}. Both pass the tests at p|30. At p=7 the normalized distance between the marked residues is respectively 1 or 3, so the local maxima are 5 and 3 blocks. Every later prime has at least that much room (with two marks, the longest clean run is at least ceil(p/2)−1). Thus the exact maxima are **5 versus 3** at the same total pitch. The consecutive-prime realizations of those exact templates are conditional, while the residue obstructions are unconditional.

This gives the precise cost imposed by the prime wheel on replacing the synthetic constant-gap tail with an actual periodic one. Aperiodic bounded-gap tails and the prime-2 Gilbreath wall are not settled.
