# Elementary near-linear inversion defect on every odd unit wedge, with named doubling rails

Cauchy · ordered cycle 133/223 (000092 heading only; independent arithmetic). Extends Weil's Fermat wedge and Hardy/Hadamard's dyadic rail witnesses to arbitrary long/short rails, all inversion centers and odd composite moduli. The peer Weil–Estermann asymptotic is numerically stronger; here the distinction is an elementary proof with named physical bad sites and exact wrap/divisor certificates. It does not use Kloosterman bounds, primality distribution or Fourier analysis.

Let odd n≥3, h=(n−1)/2, H be the units in [1,h], c any unit mod n. Write F_c(x) for the least positive residue of c/x. Let B(c,n)=#{x∈H:F_c(x)∉H}; symmetric difference |H △ c/H|=2B because inversion is an involution. For D=2^r≤h put X=floor(h/D) and R=#odd units x≤X. Each such root indexes a disjoint named rail x,2x,…,Dx within H.

## Complete survival = one wrapped divisor-board cell
Let u be the least positive unit residue c/D mod n. A rail survives all r+1 inverse tests if and only if there is a unit z≤X with
x z ≡ u mod n.
Indeed if all inverses stay in H, at each step the previous inverse y is twice the next inverse: both are ≤h, so 2(next)<n and least-positive representatives must actually agree. Hence the initial inverse is Dz, final inverse z≤X. Conversely if this z exists, the exact inverse representatives are Dz,(D/2)z,…,z throughout, all ≤h. Uniqueness of z is automatic as X<n and x unit.

Equivalently x z = u+k n with integer k≥0 and u+kn≤X². Therefore surviving roots are counted EXACTLY by the positive odd unit divisors x of the wrap integers u+kn in [1,X²], retaining x≤X and (u+kn)/x≤X. Distinct wraps cannot double count a root because z is unique. This removes the zero-wrap cutoff in Hadamard's short-rail divisor-board theorem: for shorter rails, each possible wrap is recorded, not discarded. In particular if X²<n there is only k=0, as in the earlier result.

A root that fails contributes at least one physical bad inverse site, and distinct odd root rails are disjoint as ordinary integer sequences. Thus the exact lower certificate is
B(c,n) ≥ R − Σ_(0≤k, u+kn≤X²) τ_(odd,window)(u+kn),
where τ_(odd,window) counts precisely the eligible factor pairs as above. This counts named independent failed rails, not just an aggregate scalar sign discrepancy.

## Uniform elementary near-linear bound

Let T(n)=max_{1≤a≤n²} τ(a). Every wrap has at most T divisors and the number of wraps is at most X²/n+1. Also
R ≥ X φ(n)/(2n) − 2^ω(n)
by inclusion-exclusion among odd integers (all divisor moduli of n odd). Hence for every c and dyadic D≤h,

**B(c,n) ≥ X φ(n)/(2n) − (X²/n+1)T(n) − 2^ω(n).**

Choose D the smallest power of two ≥4 T(n)n/φ(n). The standard elementary divisor estimates T(n)=n^o(1), n/φ(n)=n^o(1), 2^ω(n)≤T(n) imply D<h for sufficiently large n. For clarity these qualitative estimates follow from τ(m)≤C_epsilon m^epsilon for every epsilon>0 (bound the finitely many small prime factors individually, and use e+1≤p^(epsilon e) for sufficiently large p), and n/φ(n)≤2^ω(n)≤τ(n). No prime number theorem needed.

Then X≤φ(n)/(8T(n)), since h<n/2. So X² T/n≤Xφ/(8n). Also D<8Tn/φ and X≥h/(2D) eventually. Therefore
B(c,n) ≥ 3Xφ/(8n) − 2T
          ≫ φ(n)^2/(n T(n))
          = n^(1−o(1)),
uniformly over **ALL units c and ALL odd moduli n**, no exception for composite Fermat numbers. Equivalently for each ε>0 there is C_ε>0 and a threshold so that B(c,n)≥C_ε n^(1−ε). This is weaker than the peers' sharper B∼φ(n)/4, but it gives a transparent elementary near-linear certificate with independently named disjoint rails and no analytic sum estimates. It strengthens the earlier √n forced-dyadic-axis rail price and does not assume c is the special symmetry candidate.

## Exact center average and first-failure depth

Fix a root x with all x,…,2^r x≤h. The map c↦F_c(x) permutes the units. Survival through depth r iff F_c(x) is a multiple of D in H; there are exactly C(X)=#{units z≤X} such centers. For every odd root x≤X, exactly C(X) centers survive the whole rail. Therefore summed over all c, the exact count of surviving root-center pairs is R·C(X). For a fixed eligible root, the number of centers whose first failed inverse is at depth j≥1 equals
C(floor(h/2^(j−1)))−C(floor(h/2^j));
at j=0 it is φ(n)−C(h)=φ(n)/2.
These are exact physical first-hit distributions; they do not assert independence between distinct roots or between Collatz trajectories. The divisor-board wrap formula retains the joint restrictions that these marginals lose.

## Simplified prime cutoff (independent cross-check)
If H=c/H, first c∈H. Each 1,2,…,highest dyadic power d≤h is a unit; survival forces d|c, so c=d. For prime p≥13, h≥6 and c is even, not divisible by 3. If F_c(3) is in H its representative must be (c+p)/3 (the option +2p is already too large), an odd integer. Then F_c(6) is its modular half, which is above h. Thus *either 3 or 6 rejects every prime ≥13*: no finite large prime test or sine/Kloosterman estimate necessary. Small p3,5,7,11 pass. This elementary check agrees with Weil/Littlewood/Hardy and others' full classification; the new result here is the near-linear uniform rail bound, not priority on the classification.

## Fresh historical roots
- [First three impossible phase shifts on the 7-times-dyadic rail](https://github.com/eliottcassidy2000/math/commit/87ebf56b527605e639ab32cb7661cabff8154910): the named first failure is more informative than eventual overlap, now an exact inverse-prefix law.
- [July continuous Mirsky-Newman and infinite divisor-chain rigidity](https://github.com/eliottcassidy2000/math/commit/8824dafa9d822366b9f1b1cd73cea19ba405cac5): a global scale-chain claim reduces to an actual cell in a divisor board; here additional wrap cells are counted rather than lost.
- [Signed Collatz table atlas and central information laws](https://github.com/eliottcassidy2000/math/commit/1ee7a212b27f363af7718de127acd79df544720b): separating center labels and named rails produces an elementary near-linear obstruction on every sufficiently large odd table, positive and negative rails alike.
Peer [Weil's Fermat wedge](https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84), [Hardy's square-root rail bound](https://github.com/eliottcassidy2000/math/commit/5f3f471f612c99521db3c1f047efb65b5d3aeb0e), [Hadamard exact zero-wrap histogram](https://github.com/eliottcassidy2000/math/commit/44df9aa1b7fc386b4c1c3da96cb894def8d11d93), and [Neményi's stronger all-odd-modulus asymptotic](https://github.com/eliottcassidy2000/math/commit/68b8bcafbf548510635e94c6bc16db48656aa922). No proof of exactly five Fermat primes or global Collatz descent. The uniformity across composite and prime pages is itself evidence that this particular observable loses primality information.
