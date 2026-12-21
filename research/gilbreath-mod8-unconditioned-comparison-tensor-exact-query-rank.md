# Mod-eight signed Gilbreath comparisons without a free lower chart: exact query ranks

The [situated chart wall rank](https://github.com/eliottcassidy2000/math/blob/35ad9f2bbe7a124b1069405ec473223f8b4538db/research/euler-gilbreath-94-wall-bit-rank-vs-chart-count.md) is much smaller than full chart encoding, but it assumes a fixed lower chart. Here we remove that supplied chart in a deliberately formal comparison model: top integer residues modulo 8 known, and all comparison signs independent Boolean inputs. The full signed circuit is evaluated modulo 8. We compute the exact minimum fixed XOR-query rank for any named family of outputs, and the single-apex adaptive budget. This is a tensor information result, not independence of actual prime comparisons.

## 1. Joint quadratic modulo-four presentation
Number every gate g=(r,i) in the cone. Its sign variable s_g∈F₂ multiplies the signed difference by 1−2s_g. Let B_g be the gate value with all signs positive (ordinary signed differences of the known top row). Let C_(g,h) be the signed Pascal path count from g to h, with zero when not causally reachable; write C_(g,t) for the count to output t. For a fixed named output, expand along paths, and discard terms involving at least three sign variables modulo 8. Then after subtracting the all-positive constant and dividing by two, its normalized residue Y_t modulo 4 is exactly
```
Y_t(s) = Σ_g c_g s_g + 2 Σ_{g<h} d_gh s_g s_h  (mod 4),
c_g = − B_g C_(g,t) mod 4,
d_gh = B_g C_(g,h) C_(h,t) mod 2.
```
Order the two gates by time, and put d=0 for incomparable gates. The quadratic coefficient is the product of the signed counts joined at the *same named pair*, not a product of marginal influence counts. This is the arithmetic tensor's second comparison layer.

## 2. Exact global translation stabilizer
For a binary translation v, substituting s⊕v=s+v−2sv gives
```
Y_t(s⊕v)−Y_t(s) = Y_t(v) + 2 sᵀ M_t v (mod 4),
```
where M_t is symmetric over F₂, diagonal c_g mod2 and off-diagonal d_gh. Hence v is invisible to the whole requested output family iff M_t v=0 and Y_t(v)=0 for every t.

Let K=∩ker M_t. On K, the map v↦(Y_t(v)) is a group homomorphism for binary addition (the displayed difference is independent of s). Its values have order at most two, so divide them by two to obtain a binary linear map K→F₂^#outputs. Consequently the exact fixed XOR budget is
```
rank of stacked M_t  +  rank of (Y_t/2 restricted to K).
```
Proof of optimality: a fixed bank's nullspace must lie inside the global translation stabilizer; conversely read a linear basis of the quotient by that stabilizer. The second term can be computed on any kernel basis by literal signed forward evaluation. No search over nonlinear functions or independent low charts is needed.

## 3. Exact adaptive and certificate costs for one apex
For a single output let L(v)=Y(v) mod2=Σc_g v_g and H=ker L. On an affine coset of H, the high bit of Y is a binary quadratic function whose polar is M restricted to H, by the same substitution. At a given observed sign tape s₀, an affine certificate must have displacement space U⊂H on which Q(v)=(Y(s₀⊕v)−Y(s₀))/2 is identically zero. If polar rank on H is 2r and radical is R₀, the maximum such dimension is:
* dim R₀ + r if Q vanishes on R₀ and has split (Arf-zero) nonsingular quotient;
* dim R₀ + r−1 if Q descends with nonsplit quotient;
* dim R₀−1 + r if Q is nonzero on R₀ (one may compensate the linear restriction on an isotropic half by a nonzero radical coordinate).
These are ordinary Witt-index bounds: projection of a totally singular subspace is isotropic, and the specified dimensions are achieved by a maximal isotropic half and appropriate lifts. Thus codimension gives the exact minimum number of XOR queries in an affine certificate of the observed value.

If r>0, worst-case adaptive XOR complexity is rank(L)+r+1. Query L, then r coordinates of one symplectic half, then the resulting single linear function of the other half and radical. For the matching lower bound, some affine certificate needs the extra query: if the radical linear part is nonzero this holds on every coset; otherwise translate a nonsingular quadratic form to a nonsplit one (both values attained for r>0). Every adaptive leaf is an affine certificate, so worst-case depth cannot be smaller. If r=0 just use the remaining linear/constant distinction.

A shortcut when L≠0: if R=rank M, restriction to H has rank 2 floor((R−1)/2). Indeed the characteristic vector of the nonsingular symmetric quotient satisfies M(w,v)=L(v) and its self-pairing has parity R (split off one-dimensional nonsingular summands until the alternating remainder). If R even it lies in H and the restriction loses two ranks; otherwise loses one. This explicitly translates the binary tensor rank to an adaptive cost, and explains why a large fixed bank need not equal the adaptive budget.

## 4. Exact finite ranks on actual top half-gap residues
Use consecutive prime half-gaps starting 3 and their residues modulo 8 as the known input. Allow freely chosen formal signs at all gates; no situated lower chart is given. The following are the exact fixed query ranks from §2.

```
depth   sign variables    single apex     whole leading trace
4            10                 5                  8
8            36                13                 34
12           78                31                 74
16          136                49                128
24          300               103                292
32          528               177                519
64         2080               567               2022
94         4465               987               4374
```
At depth94 the single-apex polar/diagonal matrix rank is 986 and the final constant constraint adds one. For the whole trace stacked linear rank is 4314 and the constant map adds 60. The 91 free joint directions are exactly the translations invisible to *every* leading residue mod8. The single-apex low linear form is nonzero; its alternating rank on H is 984, and the nonzero constant restriction on ker M gives a nonzero radical linear part at every observed sign tape. Thus the single-apex adaptive budget and every affine certificate budget are **494** queries here, compared with the fixed-bank 987. This is dramatically larger than Euler's conditional situated-chart wall ranks, as it must be: those assume the interior low chart already supplied.

The replay constructs each M_t by Lucas path incidences (for every gate reaching output t, trace all earlier ancestor gates with odd path count), performs binary elimination and evaluates the literal signed folds for a kernel basis to impose the final constant constraints. The symbolic translation identity is the proof; these are exact computations for the indicated top residues.

## Meaning for proof work
The earlier half-modulus sign support solves the conditional linear comparison problem. The unconditioned next precision introduces the joined quadratic tensor, whose diagonal and off-diagonal constraints together control which sign choices can be compressed. The actual Gilbreath wall does not have freely chosen signs; the whole point of an arithmetic certificate is to use its coupled integer magnitudes and prime adjacency to reduce this potentially huge query cost. This formal calculation does not exclude a much cheaper actual-prime proof.
