# Remove fresh primes: one p-adic tower of cyclic reflected charts

The [triple-girth voltage proof](./hadamard_erdos19_triple_girth_cyclic_voltage_lift_20261212.md) and its [greedy version](./hadamard_erdos19_greedy_triple_girth_exponent_20261212.md) were written using CRT with a fresh prime sheet. The cyclic chart does not require coprimality. A carry correction lets the entire construction use one fixed odd prime p>2d, with every intermediate exponent connected.

## 1. Lift the actual sheet clock by base-M digits

Use the centered rail representation of a chart on Z/(dM), with sheet permutations f_s,g_u of Z/M, fixed centers f_0(i)=i and g_0(j)=j, and opposite rail identities f_s(i)+f_(-s)(i)=2i modulo M. Choose standard integer representatives. The carry
```
C_s(i) = (f_s(i)+f_(-s)(i)−2i)/M
```
is an integer, the same for s and −s. Choose h_0=0 and h_s+h_(-s)=−C_s(i), for instance put the entire integer on the negative rail. Choose analogous k_u(j) for the blue bank. For P=p^a index Z/(MP) as i+M z, and set
```
F_s(i+M z) = f_s(i) + M(z+s a_i+h_s(i))  mod MP,
G_u(j+M w) = g_u(j) + M(w+u b_j+k_u(j))  mod MP.
```
They are permutations because each old sheet block maps bijectively by a translation of the new digit; opposite rails now add to exactly twice the marked center mod MP by the carry identity. The reduction to the old chart is literal. The construction does not use a CRT isomorphism.

For a base contact with centered rail carry w_s=(s−1−u)/d, one has g_u(j)=f_s(i)+w_s modulo M. The transport on the new digit is
```
w−z = s a_i − u b_j + h_s(i) − k_u(j)
      + (f_s(i)+w_s−g_u(j))/M  mod P.
```
The carry changes only the constant term of the voltage. All bank-variable coefficients are the same as in the unramified lift.

## 2. Avoid the returns and keep a unit voltage

Each nonzero coefficient of a short return of length <3g is a sum of at most two rail differences: strip one simple cycle and cyclically reduce the remainder, and cancel the stem. Thus every nonzero integer coefficient has magnitude at most 2(d−1) and is a unit mod p^a. The two-cycle lemma guarantees at least one such coefficient. Greedy assignment by last live variable again forbids only one exact residue per short return.

For connectivity designate one shortest base cycle (if there are short returns to kill). In addition require its voltage to be nonzero mod p. At the last variable of that condition this excludes exactly P/p values, even after coefficients already set are accounted for. If D bounds the short-return constraints at one hub, choose P>2(D+1); then D+P/p<P. The resulting unit voltage generates the whole digit fiber and its reduction generates every intermediate p^b fiber. All intermediate maps are reductions of the very same higher chart, so they retain compatible centers, with no re-gluing.

Since the first p-power above a threshold is within a fixed factor p for fixed d, this preserves the deterministic footprint (d−1)^(5G/4+O_d(log G)) for girth ≥G, while every modulus lies on a **single tower d M₀ p^k**. If a stage starts with girth already at least its next target, no lift is needed. The theorem concerns the structured charts, not a proof of unrestricted EFL.
