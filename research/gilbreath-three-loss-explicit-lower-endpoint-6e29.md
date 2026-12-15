# The odd three-loss plateau cannot start at or below 6×10^29

The [short-interval density obstruction](https://github.com/eliottcassidy2000/math/blob/622a18a8a7dfb9b58e7d08a874d9f32afc157f2f/research/gilbreath-three-loss-short-interval-density-obstruction.md) has a strong asymptotic scale with an unspecified threshold. A weaker, fully explicit result follows from [Axler's 2024 Proposition 1 and equation (6)](https://math.colgate.edu/~integers/y34/y34.pdf#page=2): a plateau of the stated odd three-loss type starts strictly above **6×10^29**. This bounds the *lower* prime, not a verification of Gilbreath through that number.

Retain the actual consecutive half-gaps 1+Ht_i, all above prime 3, and the archived lower bounds H≥345744867421 and L≥345744867380 from the [three-loss span proof](https://github.com/eliottcassidy2000/math/blob/3171171f95ad37dcabd47ce1cd7689c7ffd31858/research/gilbreath-three-loss-actual-prime-span-pair-wheel.md). Every subinterval of length Y inside the plateau contains at most 2+Y/(H+2) primes; its full span is at least L(H+2)>1.19×10^23.

Put B=1,757,126,630,797 and x=max(A,B), where A is the first prime of the plateau; if A≤6×10^29 then x≤6×10^29. Take Y=0.06x/(log x)^3. The function x/(log x)^3 increases on this entire range. Using log(6×10^29)>68, we get Y<1.15×10^23. Further, x−A≤B, so x+Y is still inside the plateau by the preceding span bound.

Write θ for the Chebyshev sum. Axler gives |θ(z)−z|<0.024334z/(log z)^3 on z≥B. Since Y/x<0.001 and log(x+Y)≥log x, subtract at the two endpoints to obtain
```
θ(x+Y)−θ(x)
 > (0.06−0.024334·2.001) x/(log x)^3
 > 0.01x/(log x)^3.
```
As log(x+Y)<70, there are more than Y/420 primes in (x,x+Y]. But the plateau permits only 2+Y/(H+2)<Y/420. For example, Y>0.06B/29³>4×10^6 at the lower endpoint, making 2/Y<1/2,000,000, while H+2>3×10^11. This is a contradiction for all A in the claimed range, including A<B because the window starts at x=B rather than A.

This places an explicit density bound on a physical consecutive-prime window. It does not treat even failures, other loss totals, or arbitrary subsets of primes. It complements the asymptotic Baker–Harman–Pintz bound without treating that theorem's unspecified range as numerical.
