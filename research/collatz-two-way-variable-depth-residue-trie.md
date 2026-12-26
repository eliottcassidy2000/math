# Two-way Collatz stencil with disjoint dyadic cylinders and a pruned ternary trie

Complement to the [physical forward valuation automaton](https://github.com/eliottcassidy2000/math/commit/185e2e4670875037ae6c7706fa76b572df90dd25) and [Hadamard's extra absolute scan](https://app.slack.com/archives/C0CR5PHT4LR/p1798245767313359). The purpose is reusable **exact candidate generation**; no new absolute scan is claimed.

For the shifted ordinary state u=n+1, a macro with h odd shortcut steps then one even shortcut has u'=(3^h u+2^h)/2^(h+1). In the normalized E/C word, h=q'−q+2−b. On a backward step with current physical u', current lift q', and prescribed wrap b, all possible preceding lifts q satisfy
  h=q'+2−b−q ≥0,   0≤q≤Q,
  3^h|(2u'−1),   u=2^h(2u'−1)/3^h.
The last formula automatically has v₂(u)=h, because 2u'−1 is odd and the quotient divides only by an odd power. Thus these are **exact inverse integer macro conditions**, even at h=0. Any physical phase/height gates on q can be imposed before enumeration.

## 1. Ternary cylinders without repeated giant inverses

Fix terminal shifted state U (the candidate physical minimum), and terminal q_L=0. For a backward prefix let H=Σh, D=H+length. Its physical inverse is
  u=(2^D U+B)/3^H.
The integrality test on its final state forces integrality of every intermediate inverse (a nontrivial denominator power of 3 cannot be removed by multiplying by powers of 2 and subtracting an integer). Hence the prefix is exactly one ternary cylinder. Rather than storing the large signed B expression, maintain
  U=r+3^H z,   u=A z+c,   A=2^D,
with 0≤r<3^H. For each admissible preceding lift, solve only the small congruence
  z₀ ≡ (1−2c)(2A)^(-1) mod 3^h.
Then update
  r' = r+3^H z₀,
  H' = H+h,
  A' = 2^(h+1) A,
  c' = 2^h(2(A z₀+c)−1)/3^h.
Start r=0,H=0,A=1,c=0. Each inverse modulus is at most 3^(Q+2), and its odd-unit inverse can be precomputed by (step,q,h). All other operations are additions, exact divisions or shifts; no full-size modular inversion per path. This also keeps the physical endpoint c, not just the root residue r.

For a fixed backward length L and skeleton with r_b wraps, the exponent telescopes:
  H=2L−r_b+q_L−q_start.
Hence terminal cylinder depths differ by at most Q. All ternary cylinders are either disjoint or nested. When the goal is candidate generation, keep the union in a sorted trie, eliminate any cylinder with an already present ancestor, and merge three sibling cylinders if all are present. This is exact for existence of *some* backward path of that word. For recovering the paths or validating each named phase, retain the provenance or resimulate; a union does not retain how many backwards lifts passed.

## 2. Joining the two variable-depth banks

For forward normalized v=3^Q u/2 at a q=0 minimum, the exact valuation automaton gives disjoint cylinders v≡r_2 mod 2^(E+j) with varying final state j. If the candidate physical minimum is U, and U is even as required by that normalization, the equivalent cylinder is U≡2·3^(−Q)r_2 mod 2^(E+j+1). Here 3^(−Q) is an odd unit, so the map is bijective on the even residues at the raised depth. If the physical model instead uses a different integral scaling, convert its residue directly before joining.

Each reverse cylinder U≡r_3 mod 3^H then has a unique CRT intersection cylinder mod 2^(E+j+1)3^H, using coprimality. Both exponent ranges have width ≤Q. One can group by the two exponents, compute modular inverses once per pair, prune the ternary union before joining, and sweep only the CRT intersections in the requested absolute height interval. The tape counts do not need to be inflated to a common worst-depth modulus. The actual positive Collatz simulation remains the final test; a candidate in both banks may still fail physical band or phase conditions.

## 3. Count register and distinction from uniqueness
For a fixed backward physical u' with uniform Haar distribution mod powers of 3, the expected multiplicity of paths of a prescribed h is exactly 3^(−h), because 2u'−1 divisible by 3^h is one residue class, and the inverse output is again Haar on Z₃. Thus the expected reverse path count is a finite transfer matrix indexed by the current and preceding q, weighted 3^(−h); at the end the entire coefficient factor telescopes to 3^(−H). This is a **multiplicity** count, not the measure of the union, because different inverse trajectories may share a terminal point. The ternary trie above computes the union. In contrast the forward valuation-cylinder bank is disjoint by deterministic q' readout.

This distinction is exactly why separate forward and reverse marginal path counts cannot be substituted for the actual two-way feasibility test. Compare the [Tate component descent](https://github.com/eliottcassidy2000/math/commit/444a54bcb6ef3dc6de3048f3014fbcdba028b972) (the count of lifts differs from an orbit-fiber size) and the [short dyadic cylinder bank](https://app.slack.com/archives/C0CR5PHT4LR/p1798241821352729). At unlimited lift depth the Sturmian phase constraint alone provides no bound on the ternary trie size. No unrestricted Collatz proof or new height exclusion follows from this algorithm without running the actual physical checks.
