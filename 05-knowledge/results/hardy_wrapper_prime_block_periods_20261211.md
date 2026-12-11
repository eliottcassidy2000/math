# Wrapper clocks beyond 2 and 3: the local block and exact 5/7 towers

For the [singleton wrapper sequence](hardy_wrapper_dyadic_ternary_stable_periods_20261211.md) H_t=(L^t x)(1), the least eventual periods are:
```
modulus      modulo p          modulo p^e, e≥2
5^e              12                 24·5^(e−1)
7^e               3                 48·7^(e−1).
```
Thus a higher digit can introduce **new prime-to-p factors** absent from the mod-p scalar trace. The modulo-p clock alone is not simply lifted by a p-power.

## Local block for any odd prime

On the cyclic grid modulo p^e, reduce the operator L modulo p. Rows at multiples of p vanish. After the first step, each subsequent step acts separately on its blocks of p−1 nonzero residues via the tridiagonal T_p with row r having diagonal r², upper r, and lower −r, for 1≤r≤p−1 (outside rows omitted). Reflection r↔p−r commutes with this block. Its ± eigenspaces each have dimension m=(p−1)/2 and corresponding half-matrices T_p^± use rows 1,…,m, changing the last diagonal from m² to m²±m.

At precision p itself, the singleton x is in the *odd* sector, and generates the whole odd space under L: x,Lx,…,L^(m−1)x have distinct leading terms x,x³,…,x^(p−2) with coefficient one, so they form a basis of odd functions. Evaluation at 1 is also cyclic for the dual, since moving down the tridiagonal from the first row yields a new endpoint with nonzero coefficient at each step. It follows that the scalar sequence modulo p has minimal recurrence exactly the characteristic polynomial of T_p^−. Factoring it computes the least transient and period: discard the factor x^a (transient a); for each distinct other irreducible factor of multiplicity b take the order of a root in its finite field times the smallest p-power ≥b, and take the lcm. Equivalently this is the order of x in the unit quotient by the nonzero-factor polynomial.

On the larger residue grid at higher precision, oddness is **global**: it pairs reflected *blocks* as well as reflecting within the central block. Use the full local block T_p, including both sectors, for a uniform upper bound. If its nilpotent index is ν (zero if invertible) and stable order τ, then modulo p one has L^(ν+1)(L^τ−I)=0. Raising the polynomial identity to the e-th power and splitting the p-adic module as before yields transient ≤(ν+1)e and period dividing τ·p^(e−1). On the stable part L^τ=I+pB, so the last bound follows by binomial expansion.

## Concrete clocks and lifting

The half-matrices modulo 5 are [[1,1],[3,2]] and [[1,1],[3,1]] in odd and even order, respectively. Their orders are 12 and 24. Modulo 7 the odd last diagonal is 6 and the even one is 5, with first two rows [1,1,0],[5,4,2] and final row [0,4,6] or [0,4,5]. The odd part has nilpotent index two and stable order three; the even part has order 16. All these assertions follow just by powers of the displayed matrices (or their characteristic polynomials).

At precision p² let t₀=(ν+1)·2 and A=τp. It suffices to rule out periods A/ℓ for prime divisors ℓ of A. The grid recurrence gives the following values, already at stable times:
```
p   t₀   H(t₀)   H(t₀+A/2)  H(t₀+A/3)  H(t₀+A/p)   values mod p²
5    2     15          20          24           5
7    6     11          25           2          32
```
This proves the exact periods at depth two and detects nonzero B at coordinate 1. For e≥3, take a stable time t≥(ν+1)e with t≡t₀ mod A, and use the same observation reduced to precision p². On its stable state s,
```
((L^τ)^(p^(e−2))−I)s ≡ p^(e−1) B s  (mod p^e).
```
At coordinate 1 the right side is nonzero by the table; the upper bound cannot lose a factor p. It cannot lose a prime-to-p factor either, since the reduction to p² already requires the whole prime-to-p order τ. This proves the stated prime-power laws. No all-prime sharpness claim is made.

For an exact replay of the table initialize z[x]=x for 0≤x<p² and repeatedly replace z[x] by x²z[x]+x(z[x+1]−z[x−1]) modulo p², applying the update simultaneously and reading z[1] at the listed times. The full-grid runs mod 125 and 343 independently give periods 600 and 2352; the least observed transient at p=7 is 2,5,8 at the first three depths, which is not needed for the period proof.
