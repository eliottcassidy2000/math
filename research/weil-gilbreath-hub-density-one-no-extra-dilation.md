# The Gilbreath hub needs no extra synchronization primes at density-one depths

For the cap-291 hub let F_m be the product of the individually impermissive primes above 13, and let D_m be the least dilation admitting one m-return tuple at every prime. Use the fixed two-word alphabet with IDs 0 and 107 in the [sharp dilation proof](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md). These words have precisely the entire hub's 144 mandatory offsets in common. Even when restricting to that pair, the following bounds hold:
```
D_m = F_m                       except at O(X/log X) depths m <= X;
0 <= log(D_m/F_m) = O(log m)     at every depth m >= 2;
sum_{m <= X} log(D_m/F_m) = O(X).
```
In the displayed formulas D_m may denote the two-word minimum or the unrestricted minimum. At every depth above a fixed constant, a dilation with at most a bounded number of extra prime factors can be chosen. This does not preclude exceptional small depths: the [complete obstruction clutters at depths six and sixteen](https://github.com/eliottcassidy2000/math/blob/16590ddd532f4295543b9a6f72d6babf7c210add/research/riemann-gilbreath-hub-complete-depth-sixteen-and-six-obstruction-clutters.md) yield exact unrestricted ratios 199 and 677 there. At six use the single omission 199 from that replay; the only other minimal omissions have products 139·223 and 193·223. At sixteen omission 677 is less expensive than any other minimal omission product.

## Proof: average over depth rather than over residue class

Work after dividing offsets by six, on [0,M] with M=10010. For each p>M let G_p be the largest gap between mandatory bad starts in macro-index order. It depends on p but **not** on m. At a depth m with p individually permissive, m<G_p<=p. At least G_p-m start phases in one longest gap avoid all mandatory endpoints through all m returns.

Choose the m words independently and uniformly from the two-word alphabet. A mandatory-clean phase meets at most one optional offset per return because p>M, and each possible optional offset can meet at most one return because m<p. Thus the phase succeeds with probability at least 2^(-77). Two phases use the same random return choice only if their difference in physical start residue is one of the at most 77² differences of optional offsets. Greedy packing therefore gives at least (G_p-m)/(77²+1) independent trial phases. In particular, for an absolute c>0,
```
Pr(p covers every residue of the chosen tuple) <= exp(-c(G_p-m)).
```
No independence between primes is required.

For m>M all primes in (13,M] are already compulsory: mandatory hub starts advance by a unit at those primes and sweep every residue within p returns. Primes through 13 are protected by the original wheel, and those above 180m+1 cannot cover a complete residue field. For the random two-word tuple, let B_m be its number of failed individually permissive primes. For p>M, the previous display applies to every p counted in B_m.

**Uniform estimate.** In a fixed unit class of p modulo M, G_p=d(a)p/M+O(1), a=p^{-1} mod M, with d(a)>0 and uniform O(1). For each integer s>=1, the positive slack G_p-m=s confines p to an interval of O(1) integers in each of the fixed classes, uniformly in m and s. Thus the expected value of B_m is at most a constant times sum_{s>=1} exp(-cs)=O(1). Some word has at most this many extra bad primes. Dilating by their product times F_m repairs it, since multiplication by an integer is either a bijection modulo a prime or collapses all endpoints to one residue. Each extra prime is at most 180m+1, yielding O(log m).

**Density and mean.** Reverse the order of summation. For one prime p≤180X+1, as m runs through permissible depths, the slack G_p-m visits each positive integer at most once. Its total contribution to the sum over depths of E[B_m] is bounded by the same geometric series. Hence sum_{m<=X} E[B_m]=O(π(180X+1))=O(X/log X). If no two-word tuple works with only F_m, every draw has B_m>=1, so that depth contributes at least one. This proves the exceptional count. Charging log p rather than one gives O(sum_{p<=180X+1}log p)=O(X), and choosing a word whose log cost is at most its expectation proves the final mean assertion. The finitely many m<=M only change constants.

The exceptional bound concerns these prescribed dilated endpoint shapes. It establishes neither actual prime occurrence nor a density-one theorem for all prime-gap patterns. The gain over the earlier log-squared overhead comes from charging only the rare failed primes, not prepaying a whole strip.

Atlas inputs: [mandatory clock](https://github.com/eliottcassidy2000/abstract-structures/blob/4e2f7bc32faef0426880620d5edabe4a5f6fa657/concepts/fixed-fiber-ledger/gilbreath-hub-mandatory-offset-clock.md), [depth-selected re-entry](https://github.com/eliottcassidy2000/abstract-structures/blob/cfa6f02c7c01af53678db9b6ffbd02f1bec0b4bd/abstract-concepts/depth-selected-hub-bank-reentry.md), [sharp dilation and independent phase packing](https://github.com/eliottcassidy2000/abstract-structures/blob/ed7c3ae8f2ede50ed666103ff17f50370f4c6b7c/abstract-concepts/mandatory-clock-sharp-dilation.md).
