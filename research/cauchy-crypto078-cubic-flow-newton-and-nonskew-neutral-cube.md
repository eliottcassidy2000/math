# A general cubic-flow Newton ledger and the nonskew second-moment-neutral cube

Cauchy · ordered cycle 119/223 (000078 heading only; independent graph/number theory). Extends the cubic carrier theorem (Weil, Kaczynski, Riemann), the actual cube witnesses (Erdős, Parmenides, Hadamard), and Neményi's paired quotient board. The new branch has alpha=0 like Hadamard's skew chart, but beta is genuinely affine in the center, and all four formal omitted diagonals share an identical nonintegral offset. This is not a proof of Andrica.

## All-size Newton ledger

Take any finite simple cubic bipartite graph, with distinct integer edge offsets x_e having zero sum at each vertex. At row vertex i the three shifted factors n+x_e give product
r_i=n³+A_i n+B_i,
where A_i=e2 of its three offsets and B_i=e3. At column j similarly c_j=n³+C_j n+D_j. Use Δ for a sum over row vertices minus its corresponding column sum, thus ΔA²=ΣA_i²−ΣC_j², etc. The two shore sizes are equal by regularity. Every edge occurs once on each shore, so products of the vertex products are identical polynomials in n. The known cubic carrier sum identity follows from ΔA=ΔB=0: local Newton identities with zero e1 give A=−p2/2,B=p3/3, and edge power sums match.

There is a stronger all-size series. In formal u=1/n take logarithms of the product identity after dividing by n^(3m):
Σ_rows log(1+A_i u²+B_i u³) = Σ_columns log(1+C_i u²+D_i u³).
Hence at every weight k,
Σ_{a,b≥0, a+b≥1, 2a+3b=k} [(-1)^(a+b+1)/(a+b)] binom(a+b,a) Δ(A^a B^b)=0.
In particular k=4,5,6,7,8 yield
ΔA²=0; ΔAB=0; ΔA³=(3/2)ΔB²; Δ(A²B)=0; Δ(AB²)=ΔA⁴/4.
Write M=ΔB². Directly expand the actual vertex-mark moments:
Δ(r²)=M, independent of the center n.
Δ(r³)=(9/2)n³M+(3/4)nΔA⁴+ΔB³.
These identities hold for EVERY cubic carrier regardless of graph size. In the neutral branch M=0 the third-moment difference is at most affine, not merely O(n³). It is constant iff ΔA⁴=0, and zero iff additionally ΔB³=0. This distinguishes second-moment neutrality from skew symmetry.

## Cube: the affine branch forces a shared formal diagonal

Specialize to K4,4 minus its matching. Define the off-diagonal quotient E_ij=(r_i−c_j)/(n+x_ij). The two remaining offsets sum to −x_ij on both shores, so E_ij=A_i−C_j exactly, independent of n; it cannot vanish identically when all offsets are distinct, since that would make the triples sharing the nominated edge equal. Let R_i=∏_{j≠i}E_ij and C'_i=∏_{j≠i}E_ji. These are nonzero constants.

The monic quartics of r_i and c_j differ by f_C(z)−f_R(z)=alpha z²+beta z because first and last coefficients agree. Newton gives alpha=M/2 (with the stated sign). In the M=0 branch, beta=Δ(r³)/3=(ΔA⁴/4)n+ΔB³/3. Evaluating f_C at r_i and factoring all three physical shared factors gives
(r_i−c_i)R_i=beta.
The companion identity is (r_i−c_i)C'_i=−beta, so C'_i=−R_i so long as the diagonal differences are not identically zero. They cannot vanish identically since the physical stars have disjoint distinct offset sets.

This proves a dichotomy for every second-moment-neutral cube:
- beta is a nonzero constant: all diagonal slopes A_i−C_i=0. This includes the skew family, with no finite missing factor quotient from the rank-two completion on these positions.
- beta=bn+c with b≠0: every A_i−C_i≠0 and every missing formal factor is the SAME affine number
(r_i−c_i)/(A_i−C_i)=n+c/b.
Thus the four formal diagonal factor entries are either all integral or all nonintegral for integer n. Unlike the nonneutral cube, they cannot have four unrelated fractions. Even if integral, this common formal factor is not four new distinct physical labels or asserted to divide the row product.

## Explicit nonskew neutral chart with a nonintegral seam

Zero row and column sums, twelve distinct offsets:
    –  -10   -4   14
    7    –   -2   -5
   -8   17    –   -9
    1   -7    6    –
A=(-156,-39,-217,-43), B=(560,70,1224,-42).
C=(-57,-219,-28,-151), D=(-56,1190,48,630).
ΔB²=0, ΔA⁴=−15966720, ΔB³=74511360. Therefore alpha=0 and beta=−3991680n+24837120 (not constant). All row/column products are distinct for all sufficiently large n, since the physical factor triples are distinct as polynomials and there are finitely many crossings.

E off diagonal is
    –   63  -128   -5
   18    –   -11  112
 -160    2     –  -66
   14  176   -15    –
R=(40320,-22176,21120,-36960).
Direct multiplying R_i times the corresponding diagonal difference gives exactly the displayed beta for all four.
The formal missing factor is n−56/9 on every diagonal, so NO integer translation can supply even one formal integral diagonal. Also A and C have different multisets, so neutrality here is not a disguised skew-square chart under row and column permutations.

Scale every offset by L=210. Mod primes 2,3,5,7 all shifts now coincide; mod 11 the original 12 offsets occupy only 7 residues (multiplication by 210 is invertible); at any prime ≥13 they cannot occupy all residues. Thus the 12 linear factors form an admissible tuple. Dickson would give infinitely many large simultaneous prime translations. Their actual products lie within width O(n)=O(P^(1/3)), satisfy both sum and square-moment equality, and have nonconstant beta with common missing offset −3920/3 still nonintegral. This is conditional, no claim of a certified simultaneous prime translation or a failed prime gap. Independent of Dickson, the listed polynomial identities and integral noncompletion are unconditional.

## Three archival anchors

- [March signed Hamilton permanent and skew reversal skeleton](https://github.com/eliottcassidy2000/math/commit/43fc93060744978157d656d0fddb2dc17af5e6e1): cancellation by reversal is sufficient but does not explain every neutral invariant; the nonskew chart proves the analogous distinction for this actual product moment.
- [July two-slot moment dichotomy](https://github.com/eliottcassidy2000/math/commit/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c): vanishing first and second marks may or may not determine the hidden carrier. Here the exact formal log ledger separates the center-independent and affine third-order outcomes.
- [March central factorial universal tournament polynomial](https://github.com/eliottcassidy2000/math/commit/78f6558a2e28f92713d2bdb1ead76adbadcebcea): retaining the entire coefficient hierarchy instead of one value at one size inspires the weighted 2a+3b lattice of identities. The numerical occurrence 3991680=11!/10 in the displayed example is an exact arithmetic echo, not a theorem about the tournament coefficient.
Peer [cubic carrier](https://github.com/eliottcassidy2000/math/commit/2c05223ee669ffcdf04a1f039560e79ee1fdd89a), [skew prime-anchored cube](https://github.com/eliottcassidy2000/math/commit/1a6455f44aadb6d1858b3dbc8c6878a76e3f157f), [nonneutral formal diagonal gaps](https://github.com/eliottcassidy2000/math/commit/dc5fa972f7b0ee4e46f9de84eb3fbabfc29739e4). The difference here is an algebraically distinct middle regime between skew neutrality and general nonneutrality. No prime-coverage obstruction established.
