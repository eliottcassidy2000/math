# The 110-halving word reduces to two marked narrow ideals

The [all-modulus certificate](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/collatz-cheap-square-gap-exponent-110-all-modulus-receipt.md) and [integral height fence](https://github.com/eliottcassidy2000/math/blob/0630066de23b283cec7f311099381225ee46fc28/research/collatz-cheap-square-mark-110-integral-height-fence-488386395-bits.md) leave the marked quadratic norm question open. Here is an exact reduction: **two narrow ideal comparisons up to conjugation, then a finite unit-orbit test whose period divides $3\cdot2^{56}$.** This does not claim either ideal is principal.

## Exact integer reconstruction, including the last valuation

Put $C=2^{110}$, $d=(C+3)/7$, $N=(47C+253)/63$. A positive pair on the word with both square roots divisible by six is equivalent to
```
X²−dY²=N, X,Y>0,
2^58 | X,  9 | Y,  Y²≡1 mod 7,
x=(16Y²/9−1)/7 > 0.
```
Necessity of the last mark follows from integrality of $x$. For sufficiency set $u=6X/2^{58}$ for the last square root and $t=2Y/3$ for the first. Then $t^2=(7x+1)/4$. The norm identity gives
```
(C+3)(81x+119)+256 = 256C u².
```
Since $u$ is even, reduction modulo 512 gives $81x+119\equiv256\pmod{512}$. Reading the same identity modulo $512C$ now gives $243x+613\equiv256C\pmod{512C}$. This is precisely the labelled cylinder in the local certificate, including all four early valuations and the prescribed odd successor after valuation 110. Its last odd site is $u^2-(81x+119)/256$. Thus the three Pell pins are sufficient, not merely consequences of the marked word. With $9\mid Y$, the reconstructed start is prime to 3.

## Only two ideal comparisons

The certified factors in the local note show $d$ is squarefree and $d\equiv5\pmod8$, so use $O=\mathbb Z[(1+\sqrt d)/2]$. Write $N=pq$ for the two distinct split primes from the height fence, and choose prime ideals $\mathfrak p\mid p$, $\mathfrak q\mid q$. A norm point is primitive since $N$ is squarefree. Hence its principal ideal is exactly one of
```
𝔭𝔮, 𝔭 conjugate(𝔮), conjugate(𝔭)𝔮, conjugate(𝔭𝔮).
```
The norm is positive, so each relevant ideal must be **narrow principal** (change the sign of both embeddings together). Conversely a totally positive generator has norm $N$. Conjugation preserves the three marks; if a marked generator has the wrong sign of $Y$, a sufficiently large positive power of any totally positive unit that is 1 on the finite marked residue board fixes this. Thus the two checks in the narrow group are $[\mathfrak p]=[\mathfrak q]$ or $[\mathfrak p]=[\mathfrak q]^{-1}$, followed by the marked read on the appropriate generators.

Equivalently take the first two roots in the height fence, 116087327805034338618766548875574 and 132260015457299094643484869563620, and use ideals $(N,r+\sqrt d)$. The other two roots are their negatives modulo $N$.

## Finite unit clock, without writing out the unit

At 3, $d=1\pmod9$ and $N=7\pmod9$. The pin is $Y=0$ and then $X=\pm4\pmod9$. The norm-one group at this modulus is the group of units mod 9, of exponent 6. At 7, $d=5$ and $N=3$, so it is the nonsplit torus of order 8 and the permitted pairs have $X=\pm1$, $Y=\pm1\pmod7$. These two local return lists have different carriers.

At 2, choose any odd $Y_0$ with $dY_0^2\equiv -N\pmod{2^{116}}$, possible since $-N/d\equiv1\pmod8$. On the norm-$N$ surface, the dyadic pin is **equivalent** to $\alpha\equiv \pm Y_0\sqrt d \pmod{2^{58}O}$. In one direction, the square congruence forces $Y\equiv\pm Y_0\pmod{2^{58}}$. Conversely a lift of the chosen sign has the form
```
α = Y0√d + 2^57(a+b√d),   a≡b mod 2,
```
up to replacing $Y_0$ by its negative. If $b$ were odd, the cross term in the norm would have valuation exactly 58 while the square correction has valuation at least 114, contradicting agreement of the norms mod $2^{59}$. Therefore $a,b$ are even, giving the marked integer $X,Y$ with $2^{58}\mid X$. This saves one dyadic read compared with imposing the trace condition on unrestricted elements of $O$.

Any integral norm-one unit cubed is 1 mod 2, since $O/2O$ has four elements. Writing the cube as $1+2z$, the norm mod 4 forces $\operatorname{Tr}(z)=0$ mod 2, so $z$ reduces to a scalar and the cube is $\pm1$ mod 4. Repeated squaring makes the unit to the power $3\cdot2^{56}$ equal to 1 mod $2^{58}O$. The same period is divisible by 6 and 8, so also fixes both other local boards. This is a universal period bound, not a claim about the least period at 110.

This replaces an open-ended enumeration of Pell solutions by a small named ideal test and a finite marked unit read. The unknown arithmetic is still the actual narrow ideal comparison and, if principal, whether its generator orbit hits the pins. The finite clock cannot prove those facts by itself, just as the [separate-Frobenius-clock comparison](https://github.com/eliottcassidy2000/math/blob/052c2d01656f5d3c19b90cb197f4b36b501d227a/research/absolute-shtuka-two-frobenius-clocks-closed-section-obstruction.md) cannot supply global descent.
