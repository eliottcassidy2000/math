# One auxiliary prime can detect nearly the entire signed shell signal

The [exact signed-shell readout](https://github.com/eliottcassidy2000/math/blob/175ee1c4f7978cbf1febfd1f60a582caadf79f05/research/gilbreath-primorial-shell-exact-sign-readout.md) identifies the unmatched face as the exponent-3 coordinate fixed to one, and shows how much of its leading signal a unit quotient retains. Quadratic reciprocity gives a single-prime sensor for half the signal. Kummer theory gives **fraction 1−1/m for every m coprime to the support**, still using one auxiliary prime and even one final binary read. The selecting primes have exact density m^(−k) when the support contains k primes.

## Prescribe one column of the residue register

Let P be the fixed set of support primes, containing 3, and take m≥2 coprime to their product. Let K=Q(ζ_m) and L=K(p^(1/m):p∈P). The classes of the named primes in K* modulo m-th powers freely generate (Z/m)^k: if ∏p^e_p is an m-th power, a valuation over a named p yields e_p≡0 mod m. Here the named p is unramified in K since p∤m. The Kummer pairing therefore gives Gal(L/K)=(Z/m)^k, with coordinates specifying the powers of ζ_m multiplying each radical.

Choose the automorphism having coordinate 1 at 3 and 0 everywhere else. Over Q its conjugates are exactly the unit multiples of that vector: conjugation acts on ζ_m by multiplication by a unit, and changing a selected radical by a root of unity does not change the linear action. Thus its conjugacy class has φ(m) elements in a group of order φ(m)m^k. By [Chebotarev's theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=268), auxiliary rational primes Q with that class have density 1/m^k. They split in K, so Q≡1 mod m. For any such prime the power-residue map
```
χ_Q(x)=x^((Q−1)/m) (mod Q)
```
sends each named prime other than 3 to 1 and sends 3 to an element of order m: reduce the defining Frobenius action on each radical to see exactly this identity. Ignore the finitely many primes at which the previously fixed multiplier or named terms are not units.

## Decode just one bit

The limiting bulk report in the signed shell is uniform on the m possible images (translated by the fixed multiplier); every unmatched phase has the one fixed image χ_Q(3c). Therefore the single membership bit `χ_Q(drift)=χ_Q(3c)` sees all the variation visible to the m-valued report, namely fraction 1−1/m of the leading signal, whenever the bulk and facet exponent laws apply. This is asymptotic for a fixed Q, not a uniform claim while the auxiliary prime grows. A fixed finite unit quotient never attains fraction 1 in the leading formula: its facet group is nonempty. The exact 3-adic bit of the prior result still attains it, without a thin-shell asymptotic.

For P={2,3,5}, checked the least auxiliary primes by trial division and modular exponentiation:
```
m      Q       χ_Q(3)
7      2857    2564
11     32957   32502
13     25819   16209
```
The columns at 2 and 5 are identically 1 in each row. The m=7 case gives a binary read of 6/7 of the leading difference. The theorem concerns measurable sign imbalance of smooth wheel phases, not sign prediction of individual tapes or actual prime runs.
