# The 144 → 1440 Collatz test: a named return and its odd-wheel sidecar

Start with [Riemann’s all-band transfer and next residue test](https://github.com/eliottcassidy2000/math/blob/7a13b831b057a552fb9719d2131889bcdc7c61a2/research/riemann-collatz-all-band-transfer-exponential-forgetting.md). The [144-wrap Petersen bank](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) hard-separates the support-calibration bank from the raw read; use the same discipline here. The archive's [1440 octic table](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/square11_octic_langlands_collatz_20261006.md) concerns exact densities and records where a second simultaneous test loses independence. Its 1/1440 is not a Collatz density. The [archive’s 1440 reflection/torus calculation](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/01-canon/theorems/THM-1440-reflection-equals-torus.md) likewise suggests keeping the actual action around the loop, not merely the endpoint profile.

## The new arithmetic test

For a positive odd step let T_a(x)=(3x+1)/2^a. On a word with k odd steps and h halvings the return equation is
```
(2^h−3^k)x=C .
```
Since the coefficient is odd and prime to 3, the equation pins exactly one starting residue modulo 144=16·9 and modulo 288=32·9. There is no feasibility veto in this scalar equation modulo either. That is not saying that all residues obey the branch valuations, or that the rational fixed point is a positive integer. Lifting to 1440=288·5 adds the following exact veto for the return equation. If h≠3k mod 4, mod 5 pins just one residue and supplies no veto. If h≡3k mod 4, the affine action is a pure translation; closure requires C≡0 mod 5. A nonzero translation forbids the entire word, not just one seed.

For an odd modulus M prime to 6 the same statement uses G=gcd(2^h−3^k,M): the condition is C≡0 mod G, with G possible roots modulo M when it holds. An elementary prime-3 distinction: for an accelerated word of length k, being a valid inverse itinerary imposes one terminal residue mod 3^k, because
`x=(2^h y−C)/3^k`.
When this divisibility holds, every intermediate inverse value is already integral (reduce the full equation modulo each 3^j). Every intermediate or terminal odd-state value with an integral predecessor is automatically a unit mod 3. Requiring the *initial* inverse value also to be a unit deletes exactly one of the three lifts mod 3^(k+1). So a unit-only mod-3 predecessor test gives a terminal factor 2/3, not an independent factor at every gate.

## Which phase pairs really randomize the translation?

Use the mechanical gate g_i and band rule from Riemann. For a gate pair (1,0) with band zero at both ends, the possible middle bands are 0 and 1. They give halving words (2,1) and (1,2), respectively, and weights 1,z under the weighted band count (the second arrival has band zero). Their composite affine maps differ by translation 1/4 up to sign, and share slope 9/8. Hence their difference is a unit modulo any M prime to 6, even after multiplying by the suffix slopes. This is the weighted analogue of the [exact swap-cube independence](https://github.com/eliottcassidy2000/math/blob/c7b590f155d03b51bb3c91250d7a6e3e3a3738bd/research/collatz-independent-swap-join-cubes-primitive-ternary-budget.md).

Select all (1,0) pairs in a fixed gate word. They do not share a step; some share an endpoint. Partition band histories by freezing every band except the center of a selected pair with both ends zero. In a class with J selected pairs in total and s high *frozen* sites, at least R=J−2s middle bands are free switches. Their slopes and the total h match on the two arms, so the affine translations differ by independent weighted Bernoulli increments when these midpoints are summed with weights 1 and z. Use G or any odd modulus prime to 6. Each nontrivial Fourier coefficient of a single switch, divided by its total weight, has magnitude at most
```
theta(M,z)=sqrt(1−4z sin²(pi/M)/(1+z)²).
```
Consequently each specified class of the return translation has relative mass between
```
1/M − (M−1)theta^R/M  and  1/M + (M−1)theta^R/M .
```
The derivation is one multiplication per switch, followed by finite Fourier inversion. For M=5 and z=1/36, theta≈0.9816614. Four independent switches already attain all five translations (adding a two-point set of nonzero step increases a proper nonempty subset of F5 by at least one). With R large the resonant return test keeps 1/5 plus exponentially small relative error.

These are **weighted classes with the midpoints summed**, not uniformity after fixing the number of chosen upper branches, and not a positive-integer cycle theorem. For an algebraic control use the gate word (10)^m with band zero at each even checkpoint, without asserting arbitrarily long alternating gates for the mechanical clock. Each pair has h=3,k=2, so each m multiple of 4 is a mod-5 resonance. The common multiplier of each pair is 9/8≡3, whose four successive powers permute all nonzero residues. After four pairs the baseline translation is zero, and the five translation weights with denominator 36^4 are (1682209,47988,47988,47988,47988), by exact iteration. Each nontrivial normalized Fourier coefficient is (36^4−36^3+36²−36+1)/37^4. Hence after m=4b pairs the exact acceptance ratio is 1/5+(4/5)[(36^4−36^3+36²−36+1)/37^4]^b. This shows why asymptotic mixing cannot be substituted for an exact short packet count.

```js
const inv=[1,3,4,2],T=(x,a)=>(3*x+1)*inv[a%4]%5;
let F=[1,0,0,0,0];for(let j=0;j<4;j++){let G=[0,0,0,0,0];for(let x=0;x<5;x++){G[T(T(x,2),1)]+=36*F[x];G[T(T(x,1),2)]+=F[x];}F=G;}
if(F.join()!=='1682209,47988,47988,47988,47988')throw Error('weights');
``` The number of pairs and weight bound can be used for any fixed named wheel; any **single** such wheel changes only a constant factor in this weighted count, not the cycle-density exponent. A subsequent test has to exploit a growing closed modulus, or count unions of actual terminal height intervals, not apply the same mod-5 discount separately to successive blocks.
