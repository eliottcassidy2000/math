# A constructive digit decoder for the exact Haar power maps
December 10, 2026. The [null-band exact-cover criterion](https://github.com/eliottcassidy2000/math/commit/3bb5f68d97aca3a9877775e530abed58fc62378f) proves Haar preservation spectrally. The same cover now gives a direct construction of a preimage for **every** target, plus a measure-preserving separation of the unused input digits.

Fix an odd prime \(p\), exponents \(e_i\ge2\) with \(\gcd(e_i,p-1)=1\), shifts \(d_i\ge0\), and unit coefficients \(u_i\). Assume the progressions \(\{d_i+e_i k:k\ge0\}\) partition the nonnegative integers. Define
\[
 F(x_1,\ldots,x_h)=\sum_i p^{d_i}u_i x_i^{e_i}.
\]
Then \(F\) admits an explicit digit-by-digit right inverse. In fact, on a conull set, the inputs are in measure-preserving bijection with the output and an independent stream of unused fair \(p\)-ary digits. This works for wild orders as well, for example \(x^3+3y^3+9z^3\) over \(\mathbb Z_3\), or the mixed cube/ninth-power prefix code.

## What a single term can reveal at the next position

For each term use the digits of \(T_i=p^{d_i}u_i x_i^{e_i}\), not a preset order on the raw digits of \(x_i\). While the term has not started (all its leading choices so far were zero), the only possible first nonzero digit lies at its own progression \(d_i+e_i k\). At that position its leading digit can be chosen freely: for any nonzero prescribed digit, \(u_i r^{e_i}\bmod p\) has exactly one unit residue solution \(r\); choosing zero means the input valuation is still larger. If it starts at \(b=d_i+e_i k\), put \(\alpha_i=v_p(e_i)\). Its next \(\alpha_i\) digits are locked by \(r\), and **all** digits from \(b+\alpha_i+1\) onward are free. Indeed the normalized unit power map sends the unit input residue class \(r+p\mathbb Z_p\) bijectively to its output coset modulo \(p^{1+\alpha_i}\), with normalized Haar measure, by the logarithm on \(1+p\mathbb Z_p\). The next native progression position is \(b+e_i\ge b+\alpha_i+1\), so every later pivot on this term will be free. This handles the wild waiting period without guessing an input derivative.

## Construct all output digits; save the other ones

Process positions \(n=0,1,\ldots\) in order. The exact cover picks a unique pivot term at each position: the one whose progression contains \(n\).

1. Read locked and forced-zero nonpivot digits. For every already active nonpivot term that has a free digit now, take the next digit from an auxiliary stream in a fixed order of the terms.
2. The lower digits of every term have already been assigned, so the addition carry is known. Set the pivot digit to make the sum's \(n\)-th digit equal to the requested output digit. If the pivot is inactive, this is its leading choice of the preceding paragraph; if it is active, this is one of its free digits.

The procedure yields valid completed term values. Each reconstructs its unique raw \(x_i\), since the unit power map modulo \(p\) is bijective and its restriction to \(1+p\mathbb Z_p\) is injective. If a term never starts, its source is zero. Setting every auxiliary digit to zero gives a deterministic section for every output. No trial sequence or search over polynomial congruences is required.

Conversely, with original Haar inputs, in this revealing order each newly supplied digit (nonpivot free digit, active pivot digit, or inactive pivot leading choice) is uniform and independent conditional on the revealed history. This holds from the single-term chart rule and independence of the inputs. Within a step the output digit is a translate of the independent pivot digit, so exchanging the pivot digit for it preserves the conditional product law of the output and auxiliary digits. Each term starts almost surely, and then there are infinitely many auxiliary digits since \(h\ge2\). Hence recording them gives the inverse on a conull set and proves the claimed measure-preserving separation.

The zero-auxiliary section is also continuous with an explicit modulus. If targets agree mod \(p^n\), each constructed term agrees mod \(p^n\). For odd \(p\), the valuation of \(x^{e}-y^{e}\) is at most \(e\,v_p(x-y)+v_p(e)\) when \(\gcd(e,p-1)=1\): compare valuations and leading residues first, then use the unit logarithm in the coincident leading-residue case. Thus the reconstructed \(i\)-th inputs agree modulo \(p^{\max(0,\lceil(n-d_i-\alpha_i)/e_i\rceil)}\). The exact Haar identity therefore comes with a concrete decoder in the same digit addressing structure, not just an existence certificate.
