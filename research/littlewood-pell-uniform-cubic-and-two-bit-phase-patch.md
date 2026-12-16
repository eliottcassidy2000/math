# One fixed cubic reads the full dyadic Pell period in sectors 2, 3, and 6

**Proved.** This combines the [parity-selected bit](collatz-pell-one-bit-adaptive-full-clock.md), [sector-specific nonlinear recorder](ramanujan-collatz-pell-fixed-product-observer-exact-first-return.md), and [quadratic tensor phase repair](collatz-pell-quadratic-tensor-scalar-alias.md). No Pell-lift existence, Collatz join, or integer reconstruction follows.

Let the generator be M=[[u,Dv],[v,u]] for (D,u,v)=(2,3,2),(3,2,1),(6,5,2), on primitive dyadic roots. At precision 2^a for a>=4, the **top bit of x³+xy**, without knowing the sector, eventual period, or parity class in advance, always has the full stream period. No polynomial of degree at most two has this uniform property, even if its entire scalar stream is recorded.

## A gradient table and a sharp degree

Put H=2^(a−1). For a shift by half the full vector period the change is H times one of these binary directions:
| Root parity | Sectors 2,6 | Sector 3 |
|:--|:--|:--|
| (1,0) | (0,1) | (0,1) |
| (1,1) | (0,1) | (1,1) |
| (0,1) | (1,x/2 mod 2) | (1,0) |

Indeed for sectors 2 and 6 at exponent 2^j, j>=1, v2 of the off-diagonal B is j+1 and the diagonal increment has valuation 2j+2. The upper off-diagonal DB has valuation j+2. Sector 3 at exponent 2^j, j>=2, has off-diagonal valuations j+1, and its diagonal increment has strictly larger valuation. These statements follow by squaring, starting at M² or M⁴ respectively, and give full vector periods 2^(a−1) or 2^(a−2) for the even sectors depending on x parity, and 2^(a−1) for sector 3. The extra direction x/2 mod 2 really persists in both even sectors since they preserve x mod 4 on the even-x sheet.

For an integer polynomial F, the high-half increment is H times its mod-two gradient dotted with the direction. A uniform flip at every halfway time is exactly the five conditions
```
F_y(1,0)=1
(F_x,F_y)(1,1)=(0,1)
(F_x,F_y)(0,1)=(1,0)
```
over F₂. The cubic f=x³+xy satisfies all five. The bit is then anti-periodic at half the vector period and cannot have a shorter period, since the full period is dyadic.

The same five conditions are necessary even for the uniform *full scalar stream period* (without insisting on a halfway flip at all times). Each is forced by a sheet with invariant parity and invariant halfway direction: (1,0) and (1,1) in the even sectors, odd/odd in sector 3, and the two x mod 4 options on the even-x sheet of sectors 2 and 6. Failure makes the entire scalar stream invariant under half the full period on a witness sheet. For degree two, F_x can depend on y parity but not x parity, so the required F_x values at (0,1) and (1,1) are contradictory. The five independent conditions leave exactly 32 degree-at-most-three coefficient masks mod two. Equivalently x³ must occur; y and y³ must not; the two monomial pairs (xy,x²y) and (x+xy², interpreted as the separate coefficients of x and xy² together with the xy term) must satisfy the displayed gradient equations. More explicitly, c_xy+c_x²y=1 and c_x+c_xy+c_xy²=1, with constants and pure quadratic coefficients free. The only mask with just two nonzero coefficients is x³+xy.

## One scalar with the exact first equality, not just the longest period

The cubic by itself does **not** price a first return: in sector 2 at precision 32 it reads both (1,0) and its one-step image (3,2) as 1, although the full root period is 16. Replace just its bottom two bits by the following fixed phase code C (row x mod 4, column y mod 4). A star means a nonprimitive input:
```
    y=0 1 2 3
x=0  *  0 * 1
x=1  0  0 2 1
x=2  *  2 * 3
x=3  1  2 3 3
```
Set F=f−(f mod 4)+C. The same code works in every sector, and for all a>=2 the first equality of this single scalar mod 2^a is the exact vector return. At a>=4 the original high-bit period statement is unchanged (replace the bottom bits, not the high bit).

For verification, in sector 3 each primitive cycle mod 4 has four distinct colors, since M²=-I mod 4. In sector 2 all primitive mod-4 cycles are two-cycles, with different colors. In sector 6 the same holds on odd x; on even x, M fixes the root mod 4, but any odd shift changes f by 4 mod 8. Indeed a single step has Δx=4 mod 8 and Δy=0 or 4; f_x is odd and f_y even. That leading increment persists for the odd sum of steps. Thus the small shifts not accounted for by the high valuation test are all separated, except when the vector itself is already fixed at that precision.

For even shifts in sectors 2 and 6, and shifts divisible by four in sector 3, the color code is unchanged. The gradient test identifies the exact first nonzero increment at each power-of-two jump until the root returns. The same leading increment persists at every base point of such jumps since they preserve parity, including x mod 4 when needed. Summing an odd number of equal leading binary increments gives the same valuation. This rules out any premature scalar equality. Replacing only one low bit of this cubic cannot work simultaneously at every precision starting at 4: the mod-4 roots (0,1),(0,3),(3,2) have the same second bit of f, but sector 2 forces the first pair to disagree and sector 3 forces both other pairs to disagree. That triangle cannot use just one replacement bit.

Exact numerical checks: 16,128 high-bit halfway flips for a=5..11 and x,y<32; 9,828 exact first-equality checks for the patched scalar at a=2..11 using x,y<min(2^a,24). These checks test the finite input samples only; the gradation and phase proofs give the statements for all primitive inputs.
