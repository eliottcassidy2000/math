# Zeckendorf stripes on the 2,4,8 sandwich divisor board

**Proved:** one legal Fibonacci-strip companion runs through every admissible ternary depth; the two widths cannot increase their marked depth together past the original dyadic seed's depth. This is an exact obstruction to a coupled sieve on this rail, not a result on twin-prime infinitude.

Sources: [Zeckendorf–Ferrers golden norm and two widths](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), [2,4,6,8 twin-sandwich tetrahedron](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), and [marked floor staircases](https://github.com/eliottcassidy2000/math/blob/db2050da6143cc3b73acea3112169e0425a1d015/research/erdos-floor-staircase-factor-seam-two-matching-switches.md). The two widths here are of a single legal Fibonacci tile, not the Zeckendorf expansions of its dyadic multiples.

Let (a_j,b_j)=(F_(8j+2),F_(8j+1)), j≥0, using F_1=F_2=1. The center 2^t at j=0, t≥1, gives the archived 2,4,8 when t=1,2,3. Its two extensions at address j are centers 2^t a_j and 2^t b_j. Both are ≡ ε=(-1)^t mod 3, so the blocked flank in both is center−ε. Write ν for v_3 and let d_a=ν(2^t a_j−ε), d_b=ν(2^t b_j−ε). For the zero-product board at 3^r, an input on the marked flank meets the column of valuation w exactly when d+w≥r (valuation truncated at r). This is literally the compressed divisor-board row, with a different arithmetic label on its address.

## One width runs through the entire staircase

The Fibonacci shift A:(a,b)↦(a+b,a) has
```
A^8 = I + 3D,       D = [[11,7],[7,4]].
```
For k≥0, cubing inductively proves (A^8)^(3^k) ≡ I+3^(k+1)D mod 3^(k+2). Both inputs are 1 mod 3; the second coordinate of D·(1,1) is 11, a unit mod 3. So, when replacing j by j+s3^k with s=0,1,2, the next ternary digit of b_j visits all three values while lower digits are unchanged. Consequently modulo 3^r every member of 1+3Z/3^r is realized by b_j in exactly one class of j mod 3^(r−1). In particular d_b≥r always picks exactly one such class, since the desired b_j is λ^t mod 3^r with λ=−1/2. At every rung two thirds of that class fail the next rung and one third lift.

## The exact ceiling on joint depth

The shift preserves the signed golden norm Q=a²−ab−b² up to sign, so Q(a_j,b_j)=−1. If both marked depths are at least r, then a_j and b_j are both λ^t mod 3^r. Thus Q+1 reads 1−λ^(2t) mod 3^r. The lifting-the-exponent formula gives ν(1−λ^(2t))=1+ν(t)=K, proving min(d_a,d_b)≤K. The seed j=0 has both depths K, so the ceiling is sharp for every t.

There is a stronger branch description. Put b_j=1+3u. Matrix A^8 initially shows a_j≡1 mod3, and the norm equation then gives a_j≡1 mod9; write a_j=1+9v. The norm equation reduces to
```
v(1−3u+9v) = u(u+1),
```
so ν(a_j−1)=2+ν(u)+ν(u+1), interpreting ν(0)=∞. The companion branch has target u_*=(λ^t−1)/3; its distances from the two zero factors are ν(u_*)=ν(t) and ν(u_*+1)=ν(t+1), since λ^(−1)=−2. For any d_b>K, ν(u)=ν(t) and ν(a_j−1)>K; it follows that d_a=K **exactly**. Once d_b≥2+max(ν(t),ν(t+1)), the unscaled area freezes at
```
ν(a_j−1) = 2 + ν(t) + ν(t+1).
```
The consecutive t,t+1 terms arise from the actual two roots 0,−1 of the normalized norm equation. For example t=2, j=1 has (a,b)=(55,34): the two centers are 220 and 136, so the blocked lower flanks are 219 and 135, of depths 1 and 3 respectively. The difference is a genuine read from the two widths, even though both came from the same legal tile.

On this specific coupled rail, arbitrarily deep one-width marks can never yield arbitrarily deep joint marks for fixed t. A different rail, or a prime-counting result, would need new input. Independent modular replay verified 157,473 cases: nine complete clock grids and both depth statements over 24 dyadic exponents and 6,561 Fibonacci addresses.
