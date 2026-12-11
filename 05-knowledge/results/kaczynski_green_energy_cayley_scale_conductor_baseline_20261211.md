# Cayley scale moves the conductor-average Green window, not its baseline

Hadamard's critical Green mean for prime conductors extends uniformly in the Cayley scale. Let q be an odd prime, a>=1, sigma>=1/2, and Y a positive integer. Let E_Y be the squared energy of the first Y Green innovations of the infinite Möbius packet, with atom time a log n and weights mu(n)chi(n)n^-sigma. Then uniformly
```
average_(nonprincipal chi mod q) E_Y
 = [q/((q+1) zeta(2))] integral_1^Y x^(-2 sigma) dx
   + O(1 + Y/(a q) + log(2Y)/q).
```
Thus the diagonal law now extends to Y=O(aq), including a growing choice of a. At sigma=1/2 the leading term is logarithmic, not square-root cancellation of a tail. On a single character, as soon as a>=Y even the full individual finite energy agrees with its diagonal sum to O(1), without any cancellation estimate. These are variable-scale finite-energy statements, not GRH for a fixed chart.

## Collapse the truncated innovation sum before averaging

For any character, sum the exact innovations through index Y and expand the squares. Since the prefactor at index i telescopes as i^(2a)-(i-1)^(2a), the exact two-index kernel is
```
E_Y = sum_(n,m>=1) c_n conj(c_m)
                * min(n,m,Y)^(2a)/(n m)^a,
c_n=mu(n)chi(n)n^-sigma.
```
The diagonal is sum_(q does not divide n) mu(n)^2 n^-2sigma min(1,(Y/n)^(2a)). The tail n>Y is O(1/a), while the first Y terms equal the stated integral plus O(1) uniformly. Indeed counting squarefree integers coprime to q by square-divisor inversion gives x q/((q+1) zeta(2))+O(sqrt x) uniformly in prime q, and partial summation suffices.

For n<m, the kernel including the size of the coefficients is bounded by
```
(1/n) min(1,(Y/n)^(2a)) (1+(m-n)/n)^(-a-1/2).
```
If m-n runs over positive multiples of R, the sum over m is at most the integral of the decreasing summand, hence O(min(1,(Y/n)^(2a))/(a R)). Summing n costs O(Y), since a>=1. Thus the total off-diagonal of spacing R is O(Y/(aR)). Use R=1 for the single-character estimate. For the character average, orthogonality gives weight [(q-1)1_{n=m mod q}-1]/(q-2) on coprime pairs. Take R=q for the congruence term and R=1 with prefactor 1/(q-2) for principal subtraction. Both errors are O(Y/(a q)). In fact the diagonal has exactly unit weight, so the log(2Y)/q term in the opening display can be omitted when keeping the exact q/(q+1) coefficient; it records the cost of replacing that factor by one.

For example at sigma=1/2+lambda/log q and Y=q^t=O(aq), the mean divided by log q tends to (1/zeta(2))(1-exp(-2 lambda t))/(2 lambda) for fixed lambda>=0 and t>0. Thus pushing t past 1 by raising a only extends the same diagonal law. It does not solve the fixed-a infinite-tail criterion.

Archive prompts: root-ray parity energy in a Paley conference split (6e952e18), the determinant relaxation by tournament arborescences (b03097a1), and the arithmetic certificate boundary for Sha pairing (3e4fae19). They suggested collapsing the quadratic kernel before taking a conductor average and separating an exact finite diagonal from a cancellation claim.
