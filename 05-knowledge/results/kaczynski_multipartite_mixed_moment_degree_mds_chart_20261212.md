# One error-correcting chart can mix power sums and marked degree scores

2026-12-12. [Hadamard's marked-degree code](https://github.com/eliottcassidy2000/math/blob/b37df63b537d7bcdb7166113c135f5f2a49e9828/05-knowledge/results/hadamard_multipartite_marked_degree_error_correcting_code_20261212.md) fixes the low clique counts and corrects errors among the degree marks. [Sparse power ladders](https://github.com/eliottcassidy2000/math/commit/1dfcbb921d24c80a270013a475ecc09a9a014b45) allow both kinds of readings to be part of the same code, with neither type privileged.

Fix the total mass of k>=2 parts and report L>=k−1 readings. Choose any distinct proper rank cuts for maximum clique-degree scores and any distinct positive exponents other than 1 for power sums. The two lists of coordinates may be of arbitrary lengths. Then:

- **Any k−1 reported coordinates determine the entire sorted positive list.**
- The minimum Hamming distance of the combined real code is exactly L−k+2. At every interior strictly ordered positive list one can prescribe any k−2 coordinates to stay fixed and find nearby lists differing in every other coordinate.
- Consequently the chart corrects e arbitrary corrupted readings and s erasures if 2e+s<L−k+2, regardless of which readings are moment values and which are degree marks. The total mass is separately fixed in this statement.

## Why mixed subsets have no bad positions

A subset of k−1 readings has some number h of marks and q−1 powers, q=k−h. The fixed total turns the marks into proper prefix sums. Arbitrary-cut sparse moment recovery says that these h cuts and q−1 arbitrary powers reconstruct the list (when q=1 the cuts alone suffice). Thus different codewords cannot agree on k−1 coordinates.

For exact sharpness, choose the k−2 coordinates to keep fixed and add any extra coordinate. The resulting k−1 readings, together with the total, have independent gradients at a strict positive list. Indeed a linear dependence would say that a linear combination of a constant and q−1 distinct powers x^(lambda−1) is constant on each of the h+1 rank blocks cut by the h step vectors. By Rolle its derivative has at least k−(h+1)=q−1 distinct zeros inside the blocks. If nonzero, the derivative has at most q−2 zeros by the exponential-sum bound. Thus the polynomial in powers is constant and then all step coefficients vanish by examining the last block and working backward. This also covers q=1 directly, when there are only step vectors and a constant. The inverse function theorem permits the extra coordinate to vary with those k−2 readings and total fixed. No other reported coordinate can accidentally agree, because that would give k−1 agreements. This is the mixed analogue of attaining the Singleton bound, including a prescribed minimum-weight difference support. Sharpness is for real weights, not a minimum-distance claim after restricting to integer weight lists.

## Noise, without guessing which type was corrupted

On a fixed positive compact admissible weight interval, suppose each of two candidate lists is consistent with the same reports to tolerance delta except at at most e observed coordinates. Erasures are known. Below the exact decoding threshold they share at least k−1 approximately matching coordinates (mutual discrepancy at most 2delta). If there are M observed marked cuts then they share at least
```
h = min(k−1, max(0, M−2e))
```
marked cuts, and one can fill the remaining slots of a k−1 subset with jointly matching powers or further marks. If needed, discard surplus marks to use the sharper stability from the largest available mark count. The [noisy sparse theorem](https://github.com/eliottcassidy2000/math/commit/4806a6f12a490f8575dbd50cd0ef4d3645ea91bb) bounds the sup displacement by O(delta^(1/(k−h))), with linear error if h=k−1. The constant is uniform over the finitely many subsets of a fixed reporting chart. The positive lower endpoint cannot silently be removed for arbitrary power banks.

Even above the unique decoding threshold, the same combinatorics bounds the number of well-separated explanations. Write ell=L−s, a=ell−e, and D=k−1. Assume a>=D. Each distinct exact candidate (or each candidate in a pairwise-separated noisy list at separation larger than an appropriate stability radius) agrees with at least a observed coordinates. Two candidates share at most D−1 agreements. Thus the list size is at most binom(ell,D)/binom(a,D), by counting the D-subsets of agreement positions. A second bound comes from counting incidences: if there are T candidates with agreement sets truncated to size a, then their coordinate multiplicities p_i satisfy sum p_i=Ta and sum binom(p_i,2)<=(D−1)binom(T,2). Cauchy–Schwarz yields
```
T <= (a−D+1)/(a²/ell−D+1)    when a²>ell(D−1).
```
In the noisy case a maximal separated list covers the consistency set by stability-radius balls. No spacing between the part sizes themselves is required. These are guarantees on the reconstruction chart, not on the fixed-cap limits in Erdős #600.

## Receipt

For k=6, five degree scores plus four distinct power samples give L=9 and distance 5. Two arbitrary bad readings are correctable even if both lie in the moment bank. Merely applying the degree-only code with its moments assumed exact would miss that case. In the one-dimensional code case, any two codewords disagree everywhere, and above unique decoding the bound floor(ell/a) is attained by assigning disjoint groups of a received coordinates to distinct nearby profiles.
