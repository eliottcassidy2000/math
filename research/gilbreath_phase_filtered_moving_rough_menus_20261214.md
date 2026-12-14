# Phase-filtered moving menus admit a common rough launch

This combines [Shannon's phase-conditioned, joint-sieve blank tape](https://github.com/eliottcassidy2000/math/blob/884765c93a3130c971ad53dca2318c2e494244b7/research/gilbreath_adaptive_fixed_wheel_factor_bank_subpower_radius_20261214.md), [Hadamard's moving short masks and power reach](https://github.com/eliottcassidy2000/math/blob/e4e34d11388a87edc7944f1a0ff22683bd77801b/research/gilbreath_growing_rough_private_addresses_prime_corridors_20261214.md), and [Euler's whole-menu reduction and phase caveat](https://github.com/eliottcassidy2000/abstract-structures/blob/7b2a89665d97a121b1ef5f2a4d30b08947690f4e/cards/marked-ray-escape/gilbreath-universal-core-plus-deletions-rough-obstruction.md). The new points are polynomially moving marked addresses, a prescribed phase and a polylogarithmic macro-location read, and a way to remove any separate global admissibility assumption on a bounded *raw* menu.

## Statement

Fix a bound k on the number of marks, a polynomial offset exponent D>0, a constant A≥0, and a fixed modulus Q containing 2 and all primes at most k+1. In a block I⊂[X,2X] of length Δ≥X/(log X)^A, pin a reduced residue b mod Q. Pick an arbitrary raw menu U⊂[1,X^D] of ≤k integer half-gap addresses; it can vary by block, phase and X. Keep
```
 M_b={a in U : gcd(b+2a,Q)=1}.
```
The surviving menu can be empty; below assume it is nonempty. For primes p not dividing Q let ν_p count the distinct nonzero residues −2a (mod p) for a∈M_b, and set V(H)=prod_(p≤H, p∤Q)(1−ν_p/(p−1)). There is no admissibility hypothesis on U. Indeed at wheel primes all labels in M_b pass in the specified phase, and at any other prime the at most k+1 forms, including the launch, occupy fewer than p classes.

For H→∞ with log H=o(log X) and any L=o(log X), the number of primes P∈I of phase b having both properties below is
```
 (1+o(1)) [Li(sup I)−Li(inf I)] V(H)/φ(Q),
```
uniform in I,b,U:
1. P is the only prime in [P−2L,P+2L];
2. all named P+2a with a∈M_b are composite and have least prime factor >H.

There are also constants δ,τ>0 (depending on fixed parameters) for which H=X^δ and L=τ log X give the corresponding lower bound ≫Δ/(log X)^(|M_b|+1). In this version we assert a lower bound, not a fixed-δ sieve asymptotic.

Every nontrivial odd label sharing a factor with a marked label has half-distance >H. Marks that lie inside the short blank tape precede the true successor; distant marks need not. The same launch defeats a nearby-anchor strategy for **every** nonempty surviving submask of the predeclared U, even one chosen by inspecting the whole fold. What is not proved is that a real hot mark belongs to a bounded raw menu or that any surviving mark is hot. The absent condition is structural selection, not another CRT density.

## Uniform weighted sieve on prime launches

Use the standard [Bombieri mean-value estimate](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346) and the [fundamental lemma in its fixed-dimension form](https://people.math.ethz.ch/~kowalski/fouvry-iwaniec-on-a-theorem.pdf#page=5), as in the two linked prime-corridor proofs. For squarefree d≤X^(1/3) coprime to Q, at most k^ω(d) reduced classes modulo Qd arise. The error for P in I is bounded by twice the maximal centered prime-progression error up to 2X. Cauchy–Schwarz with the unweighted mean-value estimate, the trivial error ≪_Q X log²X/d, and the Euler-product bound on Σ k^(2ω(d))/d gives an error O_{k,Q,J}(X(log X)^(-J)) for arbitrary fixed J. This is smaller than the main term uniformly over I and remains so after summing O(log X) neighbor tests. The same argument applies with k+1 active residue classes.

Admissibility and ν_p≤k give the uniform lower bound V(H)≫_{k,Q}(log(2H))^(-|M_b|) and the fixed-dimension local product ratio bound. At subpower H the fundamental lemma has increasing logarithmic level ratio and gives the full rough-count asymptotic; at sufficiently small fixed δ it gives at least half the corresponding main quantity. We may use prime counts by applying the weighted statement and removing log P, since log P/log X=1+O(1/log X).

## Uniformly charge neighbors even when the marked offsets are far

Take a fixed sufficiently small η>0 and sieve a possible neighboring prime P+2j up to Z=X^η. When j≠0 and j∉M_b, the local upper sieve product divided by the *actual* main product V(H) is
```
 ≪_{k,Q} (log X)^(-1) · G(j) prod_(a in M_b) G(j−a),
 G(t)=prod_(p|t)(1−1/p)^(-1) for t≠0.
```
In fact, outside prime divisors of j and j−a, one genuinely new nonzero class is forced. Its local ratio is at most 1−1/p, with or without the original rough restriction. When a factor vanishes the pair event is impossible. The sieve upper constant can be chosen independently of δ≤η/2.

Here is the needed uniform averaging for far offsets. Set L_*=max(L, ceil(log X/sqrt(log log X))). For 0<|t|≤2X^D+2L_* and p>L_* dividing t, the logarithm of their contribution to any fixed power G(t)^s is O_s(log(2|t|)/(L_*log L_*))=o(1). For the remaining primes expand the fixed power over squarefree divisor weights c_d≥0 with c_p=O_s(1/p). Over any length O(L_*) translated interval, omitting zero, the mean numerator is at most
```
 O_s(L_* sum_d c_d/d + sum_(d | product_(p≤L_*) p) c_d)
 = O_s(L_* + (log L_*)^(O_s(1)))=O_s(L_*).
```
The first sum converges uniformly by Euler products. Hölder across the k+1 shifted factors now bounds the total cost of all nonnamed nearby primes by O_{k,Q,D}(L_*/log X) times the rough main term. This estimate does not drag a factor involving the width of the raw marked menu into the local prime tape.

## Charge primality of any named address, near or far

If j=a is named, no new sieve class appears below H. The additional upper product from p>H to Z is at most
```
 O(log(2H)/log X) prod_(p|a,p>H)(1−1/p)^(-1).
```
To bound it uniformly, split prime factors at Y=(log X)^2. Those above Y contribute 1+o(1) since log a=O_D(log X); all possible factors between H and Y contribute at most O(max(1,log Y/log(2H))) by Mertens. Hence each named-prime case costs O_D((log(2H)+log log X)/log X) times the rough main term, including those outside [P−2L,P+2L]. Sum over the at most k named marks. In the subpower case all exclusions cost o(1) on the rough scale, giving the asserted asymptotic. With fixed power reach and logarithmic tape the total excluded proportion is O_{k,Q,D}(δ+τ)+o(1); choose δ and τ small after fixing the auxiliary sieve level. It removes less than one quarter of the rough main quantity.

For the elementary phase sanity check, {1,2} is not globally admissible together with launch 0 mod 3. In reduced phase 1 mod 3 the survivor is 2, and in phase 2 it is 1. Enlarging the analysis wheel through k+1 deals with every possible saturation similarly. If a selector insists on retaining addresses eliminated in that phase, they come with explicit small factors and are not part of the private-bank obstruction. Nothing here changes the independently established exact 47-anchor all-factor optimum for the finite late corridor.
