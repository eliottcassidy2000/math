# Cycle 114/223 — 000047: Fermat circular-difference clocks, spatial gcd and binary elliptic traces

Pinned 000047 title inspires equivalence classes of finite linear states. Pure mathematical cyclic differences, following [cycle046](https://github.com/eliottcassidy2000/math/commit/affc31b25f1d28c6cccc85772ec14dd7fec5bdf9). We obtain a precise Fermat primality signature and full clock-factor distribution for the five known Fermat primes. This does NOT prove there are exactly five Fermat primes.

## Halfway Frobenius becomes a spatial shift
Let n=q+1 with q=2^h (n odd), T=1+S on binary cyclic tapes of n sites. On recurrent subspace of even-parity words T is invertible. Frobenius gives T^q=1+S^q=1+S^(-1)=S^(-1)T. Thus
```
T^(q−1)=S^(-1), T^(q²−1)=1.
```
For a recurrent word with temporal period P and spatial period d (least positive cyclic shift fixing it), this proves
```
d=P/gcd(P,q−1)=gcd(P,n)
```
because gcd(q−1,n)=1. Thus temporal gcd is EXACTLY spatial period, not only a divisor bound. The number of recurrent words of spatial period dividing d|n is 2^(d−1): a repeated length-d block has even parity since n/d odd. Möbius inversion gives exact numbers for each gcd d.

Consequently n is prime iff every nonzero recurrent binary word has temporal period divisible by n. For composite n, repeat a weight-two block of any chosen prime divisor length l<n; it has spatial period l, even parity and temporal gcd l. E.g. F5=4294967297=641*6700417 has the explicit rank-limited spatial repeat of length641, failing the all-full clock property. This is a structural certificate of primality equivalent to the original finite question, not an exclusion of every higher Fermat rung.

## The Fermat norm-one register and exact order distribution
If p=q+1 is Fermat prime with h=2^j, 2 has order2h modulo p because 2^h=−1 and h is a power of2. Every nontrivial p-root ζ in F_(q²) has degree2h; the recurrent Fourier blocks correspond to its Frobenius orbits. For u=1+ζ,
```
u^(q−1)=ζ^(-1), u^(q+1)=ζ+ζ^(-1)=t in F_q*.
```
Thus ord(u)=p*ord(t). As ζ ranges over nonidentity roots of unity of order dividing p, t ranges twice over precisely the q/2 nonzero elements with Tr_(Fq/F2)(1/t)=1. Proof: quadratic Z²+tZ+1 has no root in F_q iff absolute trace of 1/t² is1 (Artin-Schreier criterion); its roots then lie in F_(q²) and are exchanged by inversion. Trace of a square equals trace, yielding the stated criterion. This is a literal two-to-one norm-one register.

Enumerate orders of trace-one elements of F_q (inversion preserves orders). Exact counts of Frobenius blocks of degree2h by d=ord(t) are count(trace-one order d)/h, since two roots for each t, each Frobenius block of 2h roots:
```
p=3       d: 1:1
p=5       d: 3:1
p=17      d: 5:1,15:1
p=257     d: 17:1,51:3,85:5,255:7
p=65537   d: 257:9,771:15,1285:35,3855:69,
             4369:133,13107:259,21845:511,65535:1017
```
The corresponding temporal periods are p*d. Total block counts 1,1,2,16,2048. Every listed multiplicative field was constructed with primitive polynomial coefficient mask 0x3,0x7,0x13,0x11d,0x1100b at degrees h=1,2,4,8,16, respectively. Verify primitive generator X (1 for h1) by exponent q−1 giving1 and each prime divisor-reduced exponent non1; then all nonzero residues are powers of X, proving field and order certificate. Enumerate u=X^k, multiplicative order (q−1)/gcd(k,q−1), retain absolute trace1. Trace masks in the polynomial bases are 1,2,8,32,40960 respectively. These checks enumerate all roots via a field half the cyclotomic degree, not the 2^65536 tape space.

Because h is a power of2, for h>=2 write q=Q². Then q−1=(Q−1)(Q+1). In the five known Fermat cases Q+1 is itself prime, the previous Fermat prime. Trace vanishes on F_Q embedded in F_q; thus every d is divisible by Q+1. This explains the nested Fermat-factor clock without relying on an unexplained numerical match.

## Exact elliptic trace dictionary for the multiplicative order counts
For h>=2 and Q+1 prime, decompose any t∈F_(Q²)* uniquely as a*b with a∈F_Q*, b in norm-one group of order Q+1. The trace condition on t^-1 becomes Tr_(FQ/F2)((b+b^-1)/a)=1. b=1 cannot pass, and all other b have order Q+1. Put s=b+b^-1; each nonzero s with Tr(1/s)=1 occurs exactly twice.

Let d be a divisor of Q−1. With chi(x)=(-1)^Tr(x) and K(c)=sum_(x≠0) chi(x+c/x), the number C_h((Q+1)d) of trace-one inverse elements of that order is exactly
```
C_h((Q+1)d) = 1/2 sum_(ord(a)=d) [Q+1+K(a^(-1))].
```
Proof: for each a, expand the two indicators Tr(1/s)=1 and Tr(s/a)=1 using (1−chi)/2, sum over nonzero s, then multiply by2 for b. The two simple character sums are both −1, and x=s/a changes the mixed sum to K(a^-1). QED.

Moreover Q+1+K(c) is exactly #E_c(F_Q) for the nonsingular binary elliptic curve
```
E_c: y²+xy=x³+c².
```
At x≠0 divide y by x; solvability of z²+z=x+c²/x² is controlled by trace(x+c/x). Count gives Q−1+K(c), plus one point at x=0 and infinity. Therefore each period-frequency count above is **one half of a named sum of binary elliptic curve point counts over a multiplicative-order stratum**. This is a literal finite-field CA↔elliptic dictionary.

Independent direct Kloosterman sums in F_256 for d=1,3,5,15,17,51,85,255 are 31,−34,92,152,144,64,−96,−352, respectively. Substituting yields trace-one counts 144,240,560,1104,2128,4144,8176,16272, matching the five-Fermat table exactly. No inference to BSD or Fermat-prime infinitude is made.

## Fresh archive roots
- [Kloosterman spectral discrepancy synthesis S390](https://github.com/eliottcassidy2000/math/commit/b4b752c201b76e5896a0a6744e2fe669c034c3d1): the same character sum now counts a physical temporal-order stratum through elliptic points.
- [THM4861 Fermat primes as tournament path counts](https://github.com/eliottcassidy2000/math/commit/9269d70b5a40fec1ae7b4b6fc66ef5881e235fcb): five known Fermat rungs have another exact structural register in circular binary differences, not an argument no sixth exists.
- [Session86 closed norm-one ports](https://github.com/eliottcassidy2000/math/commit/b53db5119dec216bde6fd3851cce1b2aca6f76b7): the two-to-one norm-one projection yields actual field-order and adaptive spatial clock labels.
- [Prior 27/125 clocks](https://github.com/eliottcassidy2000/math/commit/affc31b25f1d28c6cccc85772ec14dd7fec5bdf9): here the same halfway Frobenius map gives the full spatial/temporal gcd identity. Peer elliptic/Paley trace and recursive symmetry discussions supply the conceptual bridge. Infinite Fermat and Gilbreath problems remain open.
