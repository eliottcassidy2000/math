# A power-trace register can be blind forever while the power-coefficient register sees the sign

The [opposite-packet comparison](https://github.com/eliottcassidy2000/math/blob/308614147cd1b0c6cb938d7269ae5b48fe32735b/research/henriksson-opposite-prime-packets-square-trace-and-aliquot-firewall.md) for Henriksson’s Euler factors separates even coefficients from proper-divisor reads. There is a sharper distinction between **coefficients** and **logarithmic traces**. This is local algebra, independent of the Selberg repair estimates.

For any even bypass length D, put P_+=(1−X)(1+X^D) and P_-=(1+X)(1−X^D). Define a_±(k)=[X^k]/P_± and b_±(k)=k[X^k] log(1/P_±). For every even step m and every r≥1,
```
b_-(mr)−b_+(mr) = 2D · 1_(D divides mr and mr/D is odd).
```
Thus the register b(m),b(2m),... is blind at **all depths** iff v₂(m)>v₂(D). Otherwise its first nonzero difference is at k=lcm(D,m). In contrast, a(m),a(2m),... always sees the sign: its first differing exponent is k=m ceil(D/m), and every subsequent exponent in this register differs.

The trace identity follows from b_+(k)=1+D·1_(D|k)(−1)^(k/D) and b_-(k)=(−1)^k+D·1_(D|k). The smallest positive multiple of both m and D has odd ratio to D exactly when v₂(m)≤v₂(D); if this fails, every larger joint multiple has even ratio. For the coefficient claim, the two geometric-series expansions at even k give a_-(k)=floor(k/D)+1 and a_+(k)=1 when floor(k/D) is even, zero otherwise. This is also why extracting every mth term and taking the logarithm cannot be interchanged.

## The degree-25 example and the lost phase

With D=24, use m=16, the address exponent in the paper. Every local trace b(16r) agrees for the two signs, but the coefficient at k=32 is already 2 versus 0. The phenomenon is exact even at the level of powered spectra: P_±=det(I−X U_±) for unitary U_±. When v₂(m)>v₂(D), the powered spectra of U_+^m and U_-^m agree. Indeed the separate roots ±1 both power to 1 and the signed D-cycles differ by a rotation of angle π/D, which becomes a permutation of the same powered roots iff gcd(D,m) divides m/2. Equivalently the decimated traces are their full power sums. So **even the full powered characteristic polynomial** does not tell which coefficient read you will obtain by extracting at multiples of m from the original Euler series.

The genuine aliquot connection is the difference between summing on a coarse power register and retaining the named proper divisor p. At p² that additional report reads 1±1. It restores the mark without waiting for a high even exponent. The [order-11 clock](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/23_89_3851_pythagorean_phase_20261208/README.md) similarly distinguishes a phase before forgetting, but the cutoff here is exactly the binary valuation of 24 and does not use 11. For the tournament GRH program this is a finite test of which marks survive powering, not an assertion about classical GRH or that the two completed functions have matching repair-prime traces.
