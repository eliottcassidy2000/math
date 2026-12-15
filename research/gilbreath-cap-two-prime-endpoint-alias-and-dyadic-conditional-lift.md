# The cap-two endpoint ambiguity occurs on consecutive primes

This realizes on the prime tape the missing type of relation in [Shannon's cap-two nonlocal last-arm model](https://github.com/eliottcassidy2000/math/blob/4115ad72ff4aae1104ee76fa6e088a5ae65b2fd8/research/gilbreath_parity_fixed_nonlocal_last_two_arms_counterexample_20261215.md). It complements the [four actual histories at the 389 seam](https://github.com/eliottcassidy2000/math/blob/eac4ff3a184f69dc00ea6564afed3c8833184a9b/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md): there the immediate apex agrees while an intermediate pair differs; here the immediate apex itself differs.

## Unconditional nine-prime witnesses

The two lists below are consecutive prime blocks:
```
1726913, 1726919, 1726927, 1726931, 1726937, 1726939, 1726943, 1726951, 1726957
3427111, 3427121, 3427129, 3427141, 3427147, 3427157, 3427169, 3427181, 3427187
```
Their half-gap tapes are respectively
```
3,4,2,3,1,2,4,3     and     5,4,6,3,5,6,6,3.
```
The full ordinary parity tape is 10011001 in both cases, hence all ordinary iteration parities agree. Every **unclipped** centered screen from depth three onward is {0,2} in both. Nevertheless, the depth-three rows are (0,0,0,0,0) and (0,0,0,0,2), giving fourth-relative-fold apices 0 and 2. Their left four cap-two seed entries even agree exactly. No inference from the common record can tell those apices apart.

**What one bit means.** On any compatible cap-two even seed of width 2^m+1, normalize by two. Every gate is XOR and the final row is the XOR of the two seed endpoints, because (1+X)^(2^m)=1+X^(2^m). The XOR of their high bits is one sufficient mark; on the witnessed common record a zero-bit decoder cannot work. When all the centered screens are {0,2}, every normalized seed is feasible in the screened model, so that endpoint XOR is, up to a constant, the unique single linear form that always recovers the apex. It need not be the only one-bit probe that works on the two displayed prime windows if those two are promised in advance.

## All four arm histories at any dyadic length, and their conditional arithmetic lift

Fix T=2^m≥4. Start from T+4 raw half-gap heights (3,1,4,2) repeated; choose signs a,b in {0,1} by replacing the first 3 by 3−2a and the last 2 by 2+2b. All four raw parity tapes are identical. Every window of length at least four has min 1, max 4 and centered difference gcd one: for interior windows this follows from the periodic block, while either edited end window still contains the untouched middle extrema and one of the neighboring values. The first-difference tape is (2,3,2,1) repeated up to its endpoint, with the first and last 2 replaced by 0 if edited. At depth two every height is 1 except an edited end, which gives 3. Therefore the third row is exactly
```
(2a, 0, …, 0, 2b)    (T+1 entries).
```
All ordinary rows from depth three are even, so each unclipped centered screen there predicts exactly {0,2}, for all four choices. At relative depth T−1 the two arm heights are (2a,2b); at relative depth T the apex is 2(a XOR b). The two classes a=b versus a≠b have identical data on every proper contiguous projection of the third row and identical feasible separate last-arm values. They are distinguished by just the one nonlocal relation.

Conditional on **Dickson's prime-tuples conjecture**, for each T and each a,b the entire tape occurs on consecutive primes after multiplication by one common odd scale M (depending only on length). To see this, let M be divisible by every odd prime up to the number of desired points, then use cumulative offsets of the differences 2M x_i. The desired offsets are admissible: they all agree mod each small prime, including 2, and do not exhaust any larger prime. For each omitted integer offset between first and last, take a distinct prime q greater than the complete offset span and force that offset to vanish mod q by CRT on the starter. This fixes an arithmetic progression for the starter; none of its forced factors hit a desired offset. Outside the CRT modulus the original admissibility survives under multiplication by the unit step of the progression. Dickson then supplies infinitely many starters making all desired offsets prime, while every omitted offset is composite for sufficiently large starters. The four choices may use different CRT progressions but the same M. Since M is odd, their common raw parity remains common, and dividing the common screen and marked values by M returns exactly the cap-two model above. This is a conditional construction at arbitrary depths, not an unconditional bounded-gap or prime-2-wall theorem.

[Replay](https://github.com/eliottcassidy2000/math/blob/b3420127151aaac7b246cba7c322e746aed737ae/04-computation/gilbreath-prime-cap-two-endpoint-marked-alias.js) verifies primality and consecutiveness of the two actual lists, the complete ordinary parity match, all unclipped screen matches, the endpoint folds, and the 28 model choices through T=256.
