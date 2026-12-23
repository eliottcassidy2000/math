# Collatz handoff harmonic transport: polylogarithmic odd-modulus mixing and exact ternary clock

This extends the source's [exact handoff](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentBoundaryHandoff.lean#L117-L121) and our [first-hit density audit](littlewood-zero-regiment-collatz-handoff-audit-first-hit-density.md). On the odd 2-adic Haar measure, the named handoff lengths m and exit valuations w are independent geometric registers with probability 2^(-m-w); successive pairs are independent. Conditioning on any odd-modulus residue of the integer start leaves this finite cylinder law unchanged by CRT.

Write F(x)=(3x+1)/2, D(x)=x/2 on an odd residue ring. The handoff m,w is exactly D^w F^m because F^m(x)+1=(3/2)^m(x+1), and then D^w completes the exact handoff. Thus modular endpoint densities are the Markov law of an explicit two-generator geometric-resolvent walk, not arbitrary independent residue guesses.

## 1. Uniform mixing away from 3

Fix odd modulus Q>1 coprime to 3, let U,V be pullbacks by F,D on complex L²(Z/Q) with uniform measure. They are unitary permutations. Write
    A_U=sum_(m>=1) 2^-m U^m=U(2I−U)^(-1), and similarly A_V.
The conditional handoff Markov pullback is P=A_U A_V. Its stationary distribution is uniform. The following quantitative gap is uniform in the modulus, including composite coprime-to-six moduli:
```
L=ceil(log2 Q)+1,    C_L=L²+20(L+1),
||P f||² ≤ C_L/(1+C_L) ||f||²  for every mean-zero f.
```
In particular after O((log Q)^2 log(Q/epsilon)) handoffs, the endpoint distribution from a fixed residue is within epsilon in total variation (e.g. bound TV by sqrt(Q−1)/2 times the L² contraction factor to power r). For fixed finite handoff count this is an exact asymptotic density over positive odd starts in that initial class, not an assertion that a particular Collatz trajectory is random.

**Proof.** For a unitary W and y=A_W x, x=(2W^-1−I)y. Direct norm expansion gives
    ||x||²−||y||²=2||(I−W)y||²=(1/2)||x−y||².
Set h=A_V f,g=A_U h,d=||f||²−||g||². Then ||f−h||²+||h−g||²=2d. Also
    ||(I−V)h||≤||f−h||/2,
    ||(I−U)h||≤3||h−g||/2
(the second follows by h=(2U^-1−I)g and commutation with U).
The affine commutator D F D^-1 F^-1 is translation by −1/4, a unit in Z/Q. Its pullback W is a word using U,V and their inverses once each. The unitary triangle inequality gives
    ||(I−W)h||≤2||(I−U)h||+2||(I−V)h||
                ≤3||h−g||+||f−h||≤sqrt(20 d).

Here is the polylogarithmic, rather than spatial Q², step. Let a_j be Fourier coefficients of h at residue j. If τ=-1/4 mod Q, define H of frequencies with centered |jτ/Q|≥1/4. Then sum_H |a_j|²≤||(I−W)h||²/2. For every j≠0, repeatedly double j; its centered phase magnitude doubles while below 1/4, starting at least 1/Q. Thus it reaches H after at most L steps. For that first path,
    |a_j|² ≤ 2|a_endpoint|²+2L sum_edges |a_(2k)−a_k|².
Sum over all j≠0. Every endpoint has at most L+1 possible initial preimages (doubling is invertible), and each path edge occurs in at most L paths (one inverse per offset), so
    ||h||² ≤ 2(L+1) sum_H |a_j|² + 2L² sum_j |a_(2j)−a_j|²
            ≤ (L+1)||(I−W)h||² +2L²||(I−V)h||²
            ≤ C_L d.
Mean-zero gives no j=0 term. Since ||g||≤||h||, rearrange to obtain the gap. No large-prime expansion theorem or uniformity hypothesis is used.

## 2. The 3-primary coordinate has finite memory instead of a spectral bottleneck

On Z/3^a, F^m(x)+1=(3/2)^m(x+1). Every handoff with length m multiplies the previous-dependent term by a multiple of 3^m, and D is a unit. After any a handoffs, dependence on the initial residue is killed exactly. Hence the 3-primary chain has a unique stationary law nu_a; r≥a steps already reach it from every initial law. It is supported only on residues prime to three. On an arbitrary odd modulus 3^a Q with gcd(Q,6)=1, after the final a handoffs the primary residue is a function ONLY of those final registers, while each of their coprime-Q maps is a permutation. Taking the prior coprime-Q mixing estimate and conditioning on the final registers gives convergence in TV to nu_a times uniform on Q with the same rate after a extra steps. This is an actual quantitative CRT product construction, not assumed independence of the two prime shores.

### Exact recursive stationary law on the ternary clock

Denote pushforwards by F_*,D_*. For stationary nu and intermediate eta=Fgeom_*nu, the equations are
    (2I−F_*) eta=F_*nu,    eta=(2D_*^-1−I)nu.
Substitution cancels F_*nu and yields
    2nu=D_*nu+(D F D^-1)_*nu.
The latter affine map is x→(6x+1)/4. Its image is 1 mod3. Consequently
```
2 nu_a(y) = nu_a(2y) + beta_a(y)
beta_a(y)=0 if y not≡1 mod3,
beta_a(y)=nu_(a−1)((4y−1)/6 mod 3^(a−1)) otherwise,
```
where division by 3 is interpreted on the integer congruence, then multiply by 2^-1 modulo3^(a−1). The beta formula sums exactly the three preimages, using consistency of the projected stationary law.

For unit y, W=ord_(3^a)(2)=2·3^(a−1). Iterating the recurrence around the full doubling clock gives an explicit linear recurrence by depth:
    nu_a(y) = [sum_(j=0)^(W−1) 2^(W−1−j) beta_a(2^j y)]/(2^W−1).
Set nu_0(0)=1. This is exact and uses only the previous prime-power layer. Nonunits have mass zero, as already shown. At a=1 it gives nu(1)=2/3 and nu(2)=1/3. At a=2 it gives weights (16,11,22,8,4,2)/63 on 1,2,4,5,7,8.

Independent integer replay by directly composing a finite geometric transition a times gives the mod27 stationary law:
```
denominator 262143
1:19264  2:5240  4:10480  5:17264  7:4816  8:4316  10:34528  11:17246  13:46570  14:9632  16:8632  17:2408  19:12784  20:23285  22:34492  23:6392  25:3196  26:1598
```
The largest cell is residue13 (46570/262143), the smallest residue26 (1598/262143). These are concrete nonuniform ternary phases even though the coprime register mixes to uniform. At a=4 the reduced denominator was again 2^54−1 in the exact replay; no all-a cancellation claim is needed.

## 3. Tilted version for valuation-surplus certificates

For s with (3/2)^s<2, the exact moment generating factor E[3^(sm)/2^(s(m+w))] is the product of the two scalar geometric sums. After dividing by this scalar, the moment-weighted transition has independent geometric parameters α=(3/2)^s/2 and β=2^(−s)/2 instead of 1/2, with normalized resolvents (1−α)U(I−α U)^-1 and (1−β)V(I−β V)^-1. For any fixed 0<α,β<1, the same proof gives a C_(α,β) log²Q spectral-gap denominator: the identity becomes ||x||²−||y||²=α||x−y||² when y is the α-resolvent, and the defect constants depend only on α,β. Thus the moment-based exponential density proof of first descent can retain named terminal odd-modulus residues, with a controlled mixing cost instead of silently assuming those residues independent of the multiplier. This is a candidate input for actual prime adjacency or congruence-based descent, not a completed transfer from Haar starts to every integer.

Archive links: [one-eighth wedge odd-table join](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640), [Paley-27 ternary carry](https://github.com/eliottcassidy2000/math/commit/9097014f59e2de7bd3ca040027e8acb75272fdad), [Petersen spectral seam](paley-nine-petersen-seam-and-vertex-degree-laws.md), and [exact first-hit cylinder transfer](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md). The product of two geometric phase resolvents is a structural harmonic dictionary for the block dynamics. It neither proves infinite actual prime sign independence nor universal classical Collatz descent.
