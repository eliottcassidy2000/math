# Least nonlinear \(131\to263\) witnesses with the actual paired count \((1,3)\)

In the shared minus phase on primes \(P\equiv1\bmod840\), let the companion denominator be \(X=(P+263)/4=786U\), with \(\gcd(U,786)=1\). The stripped parent cofactor is \(T=(P+131)/12=262U-11\). The exact least inputs whose **full** counts at 131 and 263 are respectively one and three, for each of the two nonlinear shapes, are:

| Shape of \(U\) | Least \(U\) as a factorization | Least \(P\) | Full factorization of stripped parent \(T\) |
|---|---:|---:|---:|
| \((3,2)\) | \(31^3\cdot38119^2\) | \(136097647040159281\) | \(273801433\cdot41422247\) |
| \((5)\) | \(2530111^5\) | \(325972085708979575845924666063996081\) | \(13\cdot59\cdot35416350033570140791604157547153\) |

**Both stripped parents are composite.** The previously certified [least prime-parent witnesses](https://github.com/eliottcassidy2000/math/commit/8afe56424325b26ca21d0e8461f8e3becb0200c7), and the [least companion-only witnesses](https://github.com/eliottcassidy2000/math/commit/bd99baa11b017ad0c08c7a873c497f70f71de2f0), solve different minimization problems. No Dickson assumption enters the two minima here.

## Complete bounded exclusions

The phase conditions on \(U\) are \(U\equiv26\bmod35\), \(U\equiv22\bmod263\); the minus phase at 131 is automatic from \(P=3144U-263\). Primes 2, 3, 5, 7, 131 and 263 are excluded as factors of \(U\); 11 is **not** excluded in this scan, and neither is the \(3\)-phase restriction on \(U\) used in the prime-parent search.

- For the fifth power, \(q\equiv7941\bmod9205\) is the unique base class, as in the earlier [CRT calculation](https://github.com/eliottcassidy2000/math/commit/bd99baa11b017ad0c08c7a873c497f70f71de2f0). There are 30 prime bases through 2,530,111. All but 541,831 and the endpoint fail Fermat base 2 at the input \(P\). At base 541,831, the parent denominator is divisible by \(608957017349\equiv-1\bmod131\), so that ratio supplies a second representation in addition to the input-prime ratio.
- For the mixed shape, write \(U=q^3s^2\) with distinct primes. Run \(q\) up to \(q^3\cdot11^2\le U_{\rm target}\); for each \(q\), enumerate \(s\) modulo 9205 using only the two powered CRT tests, then lift those classes up to the same cap. This gives **eight** prime-factor pairs. Six fail Fermat base 2 at \(P\). The one earlier survivor, \((31,21319)\), has parent ratio \(4045017814763/3\equiv-1\bmod131\). The numerator divides \(T\); thus both directions lie within the centered parent divisor box. Again this is a representation distinct from the input-prime ratio. No companion-count filter was used to discard either earlier survivor, so these exclusions do not depend on any classification of invisible shapes.

The [integer replay](https://github.com/eliottcassidy2000/math/blob/431fda1ac4c334b8e376b01ee822bfe6ff1947fd/04-computation/erdos242_least_nonlinear_full_paired_counts.js) checks these extra parent representations by cross multiplication, certifies both endpoint inputs and every listed factor with trial division or recursive Lucas certificates, and enumerates **all** reciprocal divisor pairs for both rows at both endpoints. In the parent, the only accepted reciprocal pair comes from \(P^{\pm1}\); the extra physical prime factors create no additional accepted ratio there. The companion has its three known collision ratios. Monotonicity of \(P=3144U-263\) proves the claimed least-input order.

The atlas distinction is between a [cofactor splitting without a new opposite read](https://github.com/eliottcassidy2000/abstract-structures/commit/e48f66b5db17d43784b5715c252e847cedebb7c1), [paired companion control](https://github.com/eliottcassidy2000/abstract-structures/commit/2f8ca63793fb0f386b14e4199d86fb241076a903), and a [short supported quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/short-arc-pairing-certificate.md). A factorization guard used to construct a sufficient family need not be a necessary invariant when optimizing its true paired count. This is a finite minimization, not an infinitude theorem or a solution of Erdős #242.
