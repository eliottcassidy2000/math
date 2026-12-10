# Erdős #25: private endpoints with deep conflicts at unrestricted primes

**Status: PROVED restricted endpoint bound.** The unrestricted
[endpoint question](https://erdosproblems.ai/wiki/research/erdos_25/unresolved_estimates#private-witness-reduction-for-endpoints)
and [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remain OPEN.

Let the distinct moduli m_i increase, let r_i ≥ m_i, and suppose
r_j is not congruent to r_i modulo m_i whenever i<j. Fix a finite
set of primes S, possibly empty. Suppose that for every *divisible*
pair m_i|m_j, the residues r_i and r_j agree modulo every prime
p outside S dividing m_i. There is no restriction on the congruences
for incomparable moduli or on higher digits, even if defects occur at
every prime. Put L=log log X. Then, for sufficiently large X,

    (1/log X) Σ_{r_i≤X} 1/r_i  ≪_S exp(C_S sqrt(log L))/sqrt(L).

The earlier [finite-prime chart](erdos25_private_endpoints_coherence_coloring_erdos_20261210.md)
froze every digit on a specified finite prime set. The saved coordinate here
is the first digit on comparability edges, not global compatibility.

## Proof

Use depth t_p=1 on S and t_p=2 elsewhere. For m, put the *entire*
p^e factor in its core d if e=v_p(m)≥t_p, and write m=dq using the
other factors. For fixed d, chart an endpoint by its digits at depths
t_p through e for each p^e exactly dividing d. Explicitly, store
floor((r mod p^e)/p^(t_p−1)). The maximum number of charts at d is

    c(d) = d / R(d),   R(d) = ∏_{p|d, p outside S} p.

The retained q form a primitive set in each chart. Indeed, if q|q'
there, the corresponding complete moduli are comparable. On p outside
S dividing the smaller q, the only necessary digit agrees by hypothesis.
On p outside S dividing d, the low digit agrees by that same hypothesis;
the chart supplies all higher digits. On S, the chart supplies all
necessary digits, because no S-prime is in q. The Chinese remainder
theorem now contradicts privacy of the later endpoint. This argument
does not assume there is a single global choice of low digits.

By the [finite primitive-set bound](https://www.renyi.hu/~p_erdos/1967-10.pdf),
the mass divided by log X from d≤D is at most a constant times

    L^(-1/2) Σ_{d≤D, admissible} 1/R(d).

Here and below admissible means that every nonzero core exponent is
at least t_p. The estimate follows from 1/r≤1/(dq), the number c(d)
of charts, and Behrend for q≤X (allow q=1 as a one-element chart).
For d>D, distinctness of the complete moduli bounds the normalized
mass by O(Σ_{d>D, admissible}1/d). In that tail use Rankin with
exponent 1/4:

    Σ_{d>D, admissible} 1/d ≤ D^(-1/4) Σ_{d admissible} d^(-3/4)
                           ≪_S D^(-1/4).

The Euler product converges because the first nonzero exponent at
every p outside S is 2. For the small cores use, for 0<s≤1,

    Σ_{d≤D, admissible} 1/R(d)
      ≤ D^s ∏_{p∈S}(1−p^(−s))^(-1)
             ∏_{p∉S}(1+p^(−1−2s)/(1−p^(−s))).

The logarithm of the products is O_S(1/s). For the second product,
use (1−exp(−u))^(-1)≤1+1/u, the bound
Σ_p p^(−1−2s)≤log ζ(1+2s), and
Σ_p 1/(p log p)<∞. The last convergence follows by integrating
Σ_p p^(−1−t)≤log ζ(1+t) on 0<t<1 and adding the convergent p^(−2)
tail. The product over S is O_S(log(2/s)) on the log scale.
Take D=L² and s=(log D)^(-1/2). This proves the stated bound.

## Sparse shallow exceptions and boundary

More generally one can choose arbitrary thresholds t_p in
{1,2,3,...,∞}, require agreement on comparable pairs through depth
min(v_p(m_i),t_p−1), and impose Σ_{p:t_p<∞} p^(−t_p)<∞. Use the same
chart split. Then Σ_{d admissible}1/d converges, so fixing D first and
then sending D to infinity gives endpoint nullity, without claiming
the rate above. In particular an infinite set of shallow exceptions
with summable prime reciprocals is allowed.

The high digits cannot simply be erased: (m,r)=(4,4),(8,10) have the
same first binary digit and private endpoints, while the bare quotient
q is 1 for both in the d-chart approach when d is allowed to vary.
Even within a fixed d one needs the retained digits: (m,r)=(4,4),(12,14)
have the same d=4 and comparable q=1,3, but different second binary
digits. Conversely (6,6),(10,11) disagree at their shared prime 2,
which costs nothing because the moduli are incomparable.

**Next obstruction:** on comparability edges with genuine first-digit
conflicts at a nonsummable set of primes, this core tail no longer
converges. The finite-board obstruction is not a lack of residue
charts; the unresolved issue is controlling their mass across scales.
