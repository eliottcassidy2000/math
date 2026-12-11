# Rule 30 shield overlap: exact return spectra at lags 14 and 16

The [boundary strip](https://github.com/eliottcassidy2000/math/commit/e541769c579315bc5ce7db7589aa3df94a357391) turns the two shield gates into a finite transfer. [Lag 8](https://app.slack.com/archives/C0CR5PHT4LR/p1797005022573799) has return lengths 2 and 3. The pattern is not monotone: at lags 10 and 12 all recurrent components are simple loops or cycles. Nevertheless at lags 14 and 16 exponential effects return, with exact respective spectral radii

    rho14^5 = rho14 + 1,               rho14 = 1.167303978...
    rho16^7 = rho16^2 + rho16 + 1,      rho16 = 1.203216033...

In either case the two-gate ambiguity probability is Theta(rho_s^w 4^(−w)) for w tending to infinity at fixed s.

**Exact finite certificate.** Number the s−1 interior sites from the driver's side, using low bits first. On states i from 0 to 2^(s−1)−1 put j=((i<<2) XOR ((i<<1) OR i)) mod 2^s. If the high bit of j is 1, delete both outgoing edges (the right boundary was broken). Otherwise keep j and j XOR 1. This is the left-driven strip recurrence with the left boundary fixed zero. Strongly connected components containing directed cycles have respective sizes:

    s=10: 1,1,2
    s=12: 1,1,2,3
    s=14: 1,1,2,9
    s=16: 1,1,2,24.

At lag 14 the nine-vertex component is literally two returning paths of lengths 4 and 5, with interchangeable choice at the common two-endpoint latch (mark 6462 and 6463; they have respective path lengths 5 and 4 to that same pair). At lag 16 the component is not asserted to have that same shape. Its characteristic polynomial is exactly x^17(x^7−x²−x−1). Thus its nonzero spectrum has the same return generating polynomial as three choices of length 5,6,7, despite a larger physical register. At lag 14 the corresponding polynomial is x^4(x^5−x−1). The normalization by 4^w and the rate bounds follow from the exact strip count. Since the leading recurrent component is primitive and all other components have smaller spectral radius, the transfer has the asserted growth order.

The certificate can be replayed by Tarjan's algorithm on the given graph and computing the two indicated characteristic polynomials by Newton identities from exact traces. No fitted growth rate or extrapolation across lags is used.
