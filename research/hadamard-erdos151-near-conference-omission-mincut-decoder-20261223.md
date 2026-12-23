# Near-conference Goodman palettes have a polynomial exact minimum-cut decoder

Extend Hardy's [Goodman/conference equality dictionary, Dec 23 seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1798027057906699) from exact equality to a quantitative **positive omission surplus**. Fermat's sharp erasure theorem for actual conference graphs is a complementary exact-equality result; the present result allows a selector, if present, to be nonregular and nonconference.

**Theorem.** Let n=4k+1, k>=64, and let O be the omitted triples of a palette on n sites. Suppose every pair belongs to at least k-1 omitted triples, and
  |O| = M0+t,  M0=n(n-1)(n-5)/24,  0<=t<=k/16.
Construct the ordinary graph on all unordered pair-addresses (N=binom(n,2) vertices) by connecting the three pair-addresses of every omitted triple into a triangle. Compute a global minimum nontrivial cut. If its number of crossing edges exceeds 2t, no selector exists. Otherwise read its two shores as the two pair colors and verify allowed triples. This decides selector existence EXACTLY; if a selector exists it is unique up to global complement, and EVERY minimum cut gives it.

The explicit stronger numerical sufficient condition is
  k-1-6t-sqrt(2t) > 2sqrt(2t)+sqrt(4k+1+28t),
so any fixed t/k<1/6 works for sufficiently large k. All arithmetic inputs are directly from O or n. No assumption that O contains a specified design is required. This is not a theorem for arbitrary #151 palettes.

## 1. Goodman surplus is an actual degree and face budget

Assume a selector exists. Let d_i be its red degrees, e_i=d_i-2k, M its set of monochromatic triples (so M is a subfamily of O), and b=|O\M|. The mixed-corner identity is
  |M| = M0 + (1/2) sum_i e_i^2,
so
  b + (1/2) sum e_i^2 = t.
In particular every |e_i|<=sqrt(2t), and b<=t. Let h_ij be the number of actual mono triples through pair ij. Since every pair has omission codegree >=lambda=k-1, h_ij>=lambda-t.

Put c_ij=omission codegree and E_ij=h_ij-lambda, E_ii=0. Then sum_{i<j}(c_ij-lambda)=3t and all summands are nonnegative. Every nonmono omitted face contributes two deleted incidences to a row at a point belonging to it. Thus for each i,
  sum_j |E_ij| <= 3t+2b <=5t.
Because E is symmetric its spectral norm is at most this maximum absolute row sum. (If O is known to be a design plus t added faces, 5t can be improved to4t.)

## 2. Seidel defect matrix

Write S for the symmetric zero-diagonal sign matrix with red +1, blue -1. Let s_i=sum_j S_ij=2e_i, and D_s=diag(s_i). For a pair i,j of color sigma=S_ij, the actual same-color common-neighbor count is exactly
  4h_ij = n-4 + sigma(s_i+s_j) + (S^2)_ij.
Indeed sum the indicator (1+sigma S_il)(1+sigma S_jl)/4 over l distinct from i,j. Therefore the full matrix identity, including the diagonal, is
  S^2 = n I - J - D_s S - S D_s +4E.
The fixed conference law S^2=nI-J is just the zero-defect case. From the triangle inequality for operator norms,
  ||S||^2 <= n +4sqrt(2t)||S||+20t,
  ||S|| <= L:=2sqrt(2t)+sqrt(n+28t).
This reads the same marked sign lift through every comparison, while the Goodman identity pays for its degree drift.

## 3. Surviving mono-triangle components are connected after ANY t extra erasures

Delete any at most t actual monochromatic triples, independently of which of the omissions were originally nonmono. For each vertex v and its red-neighbor set, make a local graph on those neighbors joined by a retained red mono triangle with v. Its minimum degree is >=k-1-2t: start from the actual h_vu>=k-1-t and erase at most t triangles. If disconnected, choose any component C. Its size m>=k-2t, and since another component also has size at least k-2t, m<=k+2t+sqrt(2t), using red degree at v <=2k+sqrt(2t). The FULL red graph on C has average red degree >=k-1-2t. Its Seidel Rayleigh quotient on the indicator of C is therefore at least
  2(k-1-2t) -(m-1) >= k-1-6t-sqrt(2t) > L,
contradiction. The same works in blue with the sign reversed. Thus all local retained red/blue neighbor graphs are connected.

The full red graph is connected as well: a smallest component would have size m<=n/2 and min red degree>=2k-sqrt(2t), giving Seidel Rayleigh >=2(2k-sqrt(2t))-(m-1)>L under the same displayed condition. Likewise blue. Consequently the graph on red pair-addresses joined by retained mono triangles is connected: at a vertex all incident red edges are linked through its connected retained red-neighbor graph, and then connectivity of the full red vertex graph propagates those local linkages. Same for blue. There are no isolated pair-addresses, since the retained codegrees are positive under the inequality.

For k>=64 and t<=k/16 the sufficient inequality follows by dividing by sqrt(k): the lower side is >=5sqrt(k)/8-1/sqrt(k)-1/sqrt(8), while the upper side is <=1/sqrt(2)+sqrt(23/4+1/k). The first is already strictly larger at k=64 and increases, the second decreases.

## 4. Why the global minimum cut decodes despite false added triangles

Every omitted triple has three pair-addresses, and contributes exactly TWO crossing edges to any cut that splits that triple, and zero otherwise. Distinct triples do not repeat an edge of this pair-address graph (two pair-addresses belonging to a triangle determine that triangle).

The true selector is a cut, splitting precisely its b<=t nonmono omitted faces, so the global mincut has size <=2t. Conversely if ANY nontrivial cut splits <=t omitted triples, delete those split triples. Among the true mono support it deletes at most t actual faces. Section3 says both true mono color components remain connected in the remaining pair-address graph. The arbitrary cut therefore cannot divide either true component; since it is nontrivial, its two shores MUST be exactly the selector's two colors, up to complement.

Thus if any selector exists, the global mincut recovers it exactly. If no selector exists, mincut>2t already certifies failure, or verification of the read cut against all allowed triples rejects it. This is sound even if a false low cut exists in a no-selector input. Ordinary deterministic global graph mincut is polynomial time; so is the check of every allowed triple. No search over choices of which extra omissions are false is needed. In particular this is a robust mincut-decoding result, not merely the nearest-codeword uniqueness statement.

## 5. Checks and archive connections

The simple k>=64, t<=k/16 rule checked the integer worst t for k=64,...,10000 (9,937 checks). The matrix and budget identities above are exact algebraic proofs. The threshold is sufficient, not asserted sharp.

- Hardy's conference equality/unique mono-component dictionary and Fermat's sharp conference erasure threshold are the exact geometric starting point. The new proof works despite degree defects and extra omitted faces.
- [Gauss cube/Petersen shared-prime actual incidence](https://github.com/eliottcassidy2000/math/commit/bd65f112cde2a28c4d62c05eb0764a2ba3280dd8): the same physical support carries signed and unsigned information; use the defect of the named common lattice, not separate scalar summaries.
- [All incidence-nine palette selector](hadamard-erdos151-all-incidence-nine-sharp-palette-selector-20261223.md): a sharp low-incidence solution of one universal class; the present family can have very large allowed incidence, but strong near-conference omission structure.
- [Three-residual block glue](hadamard-erdos151-three-residual-block-dumbbell-frontier-20261223.md): local connectivity of the boundary receiver replaces a generic search, here global connectivity persists through a quantitatively priced number of omitted marks.

This is a new polynomial-time solvable class at large size and high incidence. It does not cover sparse omission codegree gaps outside the stated surplus conditions, or unrestricted Erdős #151.
