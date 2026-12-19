# Every fifth read of the integral Chan–Pak zero line

The [four-read line](https://github.com/eliottcassidy2000/math/blob/e397996be3d4d1c221e4eb28569c691d467876f3/research/chan-pak-cubic-clock-four-point-line.md) has offsets 0,13,16,17 in the recurrence f(n+3)=f(n+2)+f(n+1)+f(n). It is a translate of the classical Tribonacci integer zero pattern, not merely the first four hits in an offset scan.

**Exact fifth-read law.** Let T be the standard two-sided Tribonacci sequence with (T(0),T(1),T(2))=(0,1,1). For any integer recurrence state x=(f(s),f(s+1),f(s+2)), let h be the content of x and D the gcd of the four line reads. For any finite set R of additional integer offsets the new gcd is
```
gcd(D, {h T(r−17) : r in R}).
```
In particular for a primitive state there is a universal one-dimensional test, independent of clock type and of the base time. The same named bank of four plus the additional reads has integer Smith factors 1,1,gcd({T(r−17) : r in R}), taking the gcd of an empty list to be zero. This applies at all primes and precisions, not just irreducible clock primes.

**Proof.** Write x=(u,y,z) and put b=47y+56z, c=21y+25z. This is a unimodular frame (the two-by-two block has determinant −1); its last basis vector in the original state coordinates is (0,56,−47). By backward recurrence that vector is (T(−17),T(−16),T(−15)). In the new frame the marked rows at 13 and 16 on the first two coordinates are (274,9) and (1705,56); the determinant is −1 and both third coordinates vanish. Therefore D=gcd(u,b). For every integer offset r the coefficient of c in the read is T(r−17), by linearity and the invertibility of recurrence in both directions. In particular f(s+r)≡c T(r−17) mod D. Since gcd(D,c)=h, multiplication by c or h gives the same gcd with D when applied to any integer. This proves the formula. Subtracting the first two columns' contributions by row operations leaves a one-column bank on the last coordinate, which proves the Smith assertion.

**No fifth integral hit on this line.** The [integer-zero theorem, stated also in Bilu–Luca–Nieuwveld–Ouaknine–Worrell, Theorem 2.3](https://people.mpi-sws.org/~joel/publications/tribonacci22.pdf#page=6), gives T(n)=0 exactly at n=0,−1,−4,−17. Thus no other offset lies on this particular rational line, at any distance in either direction. This does not classify other lines or preclude extra hits modulo prime powers. The two additional *twisted rational* zeros in the same paper do not give integer offsets; they translate to 46/3 and 52/3 under r=n+17.

**Five-adic example.** For a primitive state whose four marked reads vanish mod 125, the fifth value at offset r vanishes mod 125 precisely on the following 15 classes modulo 775:
```
0, 13, 16, 17, 78, 171, 233, 326, 388, 481, 532, 534, 543, 636, 698
```
This includes the actual interval/interval state at length 294 from the four-read report. To reproduce, advance (0,56,−47) mod 125 through 775 steps, log zero first coordinates, and check the state returns. For any fixed extra offset not in {0,13,16,17}, the universal primitive-state precision cap is exactly ν_p(T(r−17)); at a given actual clock the four original reads may impose a lower cap.
