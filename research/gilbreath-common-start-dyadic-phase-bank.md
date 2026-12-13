# A common-start Gilbreath bank uniform in a growing dyadic phase register

The [prime/twice-prime bank](https://github.com/eliottcassidy2000/math/commit/5cf04ce21fc5e76ba43184c16fae5e62151cd6f7) is already of the correct order. Start from every label
```
Y=2^a q  in (X,2X),   a>=0,   q an odd prime,   X=2^k.
```
After a small deletion this gives (2+o(1)) X/log X labels with a single legal start class at every prime after dilation by two, and it is asymptotically uniform in every phase modulo 2^m for 2^m=o(log X). The odd and even labels give apex zero and two in the existing append model.

## Common admissibility

Write L=log X and take T=4X/L. First sum the prime number theorem over a<=A=floor(4 log_2 L). The remaining tail has at most O(X/2^A) labels, because such labels are multiples of 2^(A+1). Uniformly on the first range the dyadic prime interval has size (1+o(1))X/(2^a L); summing gives (2+o(1))X/L. To impose the shared hole, retain only labels with q>T. The omitted layers have 2^a>X/T=L/4. Their total is O(X/L^2) by the dyadic interval prime-count upper bound and a geometric sum (and the same large-a tail). Thus the leading asymptotic is unchanged.

For the deleted labels the lost density *within each class* is bounded as follows. Nonzero classes modulo 2^m have valuation a<m, hence q>X/2^m>T and lose none. The zero class has size asymptotic to 2X/(2^m L), and loses at most O(X/L^2), a relative O(2^m/L)=o(1).

The fixed labels are the previous {-1,2,4,...,X}. For odd p<=T the restricted bank and the fixed labels omit zero. For p>T there are at most (2+o(1))X/L+O(log X)<p labels total, hence some missing residue. Dilation handles p=2 as in the original construction. In fact the restricted bank is the entire interval of labels omitting zero at all odd primes up to T: T^2>2X so there can be at most one odd prime factor, of exponent one, and no pure power of two lies in (X,2X).

## Phase asymptotics

For a nonzero residue b modulo 2^m, put a=v_2(b)<m. The condition on q is one reduced residue modulo 2^(m-a). By the Siegel–Walfisz prime number theorem in progressions (as used in [Green's primary paper, Proposition 4.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf)), uniformly in m and b with 2^m<=L^C, the untruncated class has size
```
(1+o(1)) [X/(2^a L)] / 2^(m-a-1) = (1+o(1)) 2X/(2^m L).
```
The zero class sums complete layers a>=m. Truncate at A=max(4,C+4) log_2 L, bounding the remaining multiples trivially as before; the geometric sum gives the same asymptotic. By the deletion estimate above this uniform phase law holds for the *common-start* bank when 2^m=o(L), not when 2^m is an arbitrary power of L. For any fixed exponent c<1 one can therefore retain up to L^c essentially equal phase classes, or trim to perfectly equal sizes while keeping (2+o(1))X/L labels. The size barrier for this particular zero-hole bank is genuine: modulo 2^m the zero class is empty once 2^m>=2X/T, because q>T would give Y>2X.

These are counts of admissible candidate labels and their append outcomes, not a theorem that they occur in the actual consecutive prime sequence.
