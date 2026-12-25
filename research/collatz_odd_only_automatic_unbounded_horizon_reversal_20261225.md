# Odd-only finite-state comparison: arbitrarily slowly growing odd horizon forces actual-pair reversal (2026-12-25)

This strengthens the odd-even [bounded run-pair obstruction](https://github.com/eliottcassidy2000/each-problem/commit/7abf1dea43f07970c4ebdb6246525fa751564ecc) in a different direction. The ambient alphabet remains synchronous low-digit-first binary with zero padding. No even vertices appear in the resulting spurious cycle.

**Theorem.** Write A(x)=(3x+1)/2^v2(3x+1) on positive odd integers. Let R be recognized by a complete deterministic finite automaton on synchronized binary pairs, low digit first. Let H(x) be ANY nondecreasing, unbounded positive-integer function. Suppose R contains (x,A^t(x)) for all 1≤t≤H(x), whenever endpoints lie in the domain. Even if restricted to positive odd integers prime to 3, R has infinitely many disjoint two-cycles of arbitrarily large actual halted-basin vertices. Each reverses a genuine positive-length accelerated odd orbit pair. This in particular rules out any such transitive comparator containing all odd edges. Fixed bounded H is **not** excluded by this argument.

The cycles can be found inside the basin of any positive odd target prime to 3. Thus no conjectural divergent trajectory is needed.

## Long low-digit padding, using an odd predecessor rather than an even doubling

For an odd z prime to 3, choose k≥2, followed by arbitrarily large j such that
```
2^j z ≡ -1 mod 3^(k+1).
```
Such j exist in one residue class because 2 generates the units modulo 3^m (the order is 2*3^(m-1), immediately from v3(2^(2*3^s)-1)=s+1).
Set
```
y = 2^k(2^j z+1)/3^k - 1.
```
Then y is odd, y≡-1 mod3, and has k-1 consecutive accelerated steps with exponent 1, followed by one step to z; the last odd precursor is
```
x_J(z) = (2^J z-1)/3,   J=j+1.
```
For k≥2, y and x_J(z) are distinct, the pair y→x_J(z) requiring k-1 odd departures. Taking j large makes y>z, and
```
J-ell(y) >= k log2(3/2) - log2(z+1)
```
where ell is binary length. Indeed y<2^j (2/3)^k(z+1) and ell(y)≤log2(y)+1. Thus choose k first to make the gap as large as required, and j afterwards in its infinite congruence class to make y arbitrarily large. No inference about unstopped trajectories.

The low J digits of x_J(z) are the first J digits of the 2-adic integer -1/3, namely 1,0,1,0,... (least significant first). More precisely, with z_J in [0,2^J) representing -1/3 modulo 2^J,
```
x_J(z) = z_J + 2^J (z-t_J)/3,
t_J = (1+3z_J)/2^J in {1,2}.
```
The suffix after J depends only on z and J parity. For z≥5 it is nonzero, so the prefix always exists in the finite canonical numeral. If J is changed by a multiple of 6, the new x_J is again integral and its residue modulo 3 is unchanged, since 2^6≡1 mod9.

## Pigeonhole on odd-prefix states and variable horizons

Let N be the number of states. Choose y_0>3 in the halted basin of a desired odd prime-to-3 target (an arbitrarily large single odd predecessor exists: choose 2^j z≡1 mod3 but not mod9, and j arbitrarily large in that residue class). Construct y_0<...<y_(6N) inductively by the preceding formula, with z=y_a and chosen k_a,j_a, J_a=j_a+1.

At step a, put L_a=1+sum_{b<a} k_b. Choose M_a≥3 so large that H((2^M_a-1)/3 rounded DOWN)≥L_a. First choose k_a≥2 large enough that the displayed gap bound guarantees J_a-ell(y_(a+1))≥M_a. THEN choose j_a arbitrarily large in the required congruence class, so H(y_(a+1))≥k_a-1 and y_(a+1)>y_a. This order is essential: the transferred smaller numeral's height is controlled by k, not by j.

For each y_i run the automaton on the prefix pair consisting of ell(y_i) low alternating digits of -1/3 on the first coordinate and the full canonical numeral of y_i on the second. Record its state and ell(y_i) modulo 6. Among the 6N+1 values there are i<r with equal records. Put a=r-1 and z=y_a. Set J=J_a and
```
J' = J + ell(y_i) - ell(y_r).
```
Then J'≡J (mod6), J'≥M_a, both x_J(z),x_J'(z) odd and prime to 3 (the former is reached after k_a-1≥1 exponent-one steps). The aligned pair suffixes of (x_J(z),y_r) and (x_J'(z),y_i) following their respective recorded prefixes are identical: the alternating section has equal length and parity, the high suffix after J/J' agrees, and second-coordinate padding is zero forever. Determinism gives
```
R(x_J(z),y_r) iff R(x_J'(z),y_i).
```
But x_J'(z)→z=y_(r-1)→...→y_i is a physical accelerated orbit segment of length 1+sum_{b=i}^{r-2}k_b≤L_a. By J'≥M_a and monotonicity of H the pair is in the required horizon, hence accepted. Therefore R(x_J(z),y_r) is accepted. The opposite pair y_r→x_J(z) is a physical segment of length k_a-1≤H(y_r), so it too is accepted. These distinct vertices form the desired 2-cycle. All are above y_0 and have actual halted paths to the target. Taking y_0 arbitrarily large makes the cycles disjoint and unbounded.

If the domain contains all odds rather than only prime-to-3 odds, recording length mod2 suffices; one can use 2N+1 chain sites instead. With a fixed horizon H, however, the construction cannot choose arbitrarily large k_a or transfer the increasingly long physical orbit. That is the sharp remaining logical gap, not evidence for an acyclic comparator.

## Archive connections

- [Stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1): all witnesses stay in one target's basin.
- [First-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): actual pair duration remains marked, while the comparator reuses the same digit state.
- [Partial-bit ranking](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): the odd prefix seam is now the periodic 2-adic rational -1/3 rather than a pure run of zero digits. This is a periodic carry obstruction, not a proof of ordinary Collatz convergence.
- [Plasma's pinned automatic relations source](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p06_certificates/automatic_relations.tex#L2010-L2194), previously deobfuscated in the bounded run-pair result.
