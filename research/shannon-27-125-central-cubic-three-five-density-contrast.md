# The 27 and 125 cubic ramification contrast

This is a local theorem for the centered Pollock cube moment, not a positivity or global representation theorem. Let
D_{p,m}(r)=p^{-(m-2)r} # {x in (Z/p^r)^m: sum x_i=sum x_i^3=0 mod p^r}.
Use D(0)=1. For shifted tetrahedra F(x)=(x^3-x)/6 these are precisely the two fixed moments (the division by 6 has to be accounted for separately at 3).

## General central branch
For r>=3, restrict to every x_i=0 mod p. Write x=p y. The linear equation loses one digit and the cubic equation loses three. Each solution modulo p^{r-3} has p^{2(m-1)} lifts to y modulo p^{r-1} satisfying the linear equation. Consequently the central branch contributes exactly p^{4-m} D_{p,m}(r-3) to D_{p,m}(r). The two chart weights at (p,m)=(3,3),(5,5) are 3 and 1/5. Three is a growing coefficient, five a contracting coefficient: this is a precise cubic arity transition, with base lifts 27 and 125. The critical arity for a central branch of degree-three and one independent linear moment is four.

## The 27 rail
Eliminate z=-x-y; the cubic expression becomes -3xy(x+y). Put R=r-1 and K=ceil(R/3). For x,y uniformly distributed in Z_3, condition on k=min(v3 x,v3 y). After dividing by 3^k, if R-3k>0, exactly one of x,y,x+y can be divisible by 3 on a primitive residue. The three disjoint events each have measure (2/3) 3^{-(R-3k)}, so their total is 2*3^{-(R-3k)}. For k>=K the condition is automatic. Hence
P(v3(xy(x+y))>=R)=3^{-2K}+3^{-R}(3^K-1).
Multiplying by 3^r gives the exact normalized density
D_{3,3}(r)=3^{r-2K}+3(3^K-1).
In particular for j>=0:
D(3j+1)=6*3^j-3,
D(3j+2)=10*3^j-3,
D(3j+3)=12*3^j-3.
Thus the central singular family is genuinely growing, not an artifact of a heuristic slope. The excess 3-adic digit in the cubic is intrinsic to the three-leg identity.

## The 125 rail
Over F5 the cubes of ±1 are ±1 and of ±2 are ±3. Write a and b for the signed count imbalances of the two pairs. The two moment tests give a+2b=a+3b=0, hence a=b=0 mod 5. The five slots either have all the same nonzero entry (4 possibilities), or are balanced in pairs. The balanced cases number 1 (all zero), 40 (one pair), 60 (two identical-type pairs and a zero), 120 (one pair of each type), for 221. Thus there are exactly 225 solutions. Derivative rank fails exactly where all squares coincide, which here means the five constant tuples. The 220 regular tuples contribute 220/5^3=44/25 at every positive depth by ordinary lifting.

At depth at least 2 the four nonzero constant tuples do not lift: x_i=a+5y_i and sum x_i=0 mod25 force sum y_i=-a mod5. Then sum x_i^3 =5a^3+15a^2 sum y_i = -10a^3 mod25, nonzero. Only the origin chart remains singular. Therefore D(1)=225/125=9/5; D(2)=44/25+1/25=9/5; for r>=3,
D_{5,5}(r)=44/25+(1/5) D_{5,5}(r-3).
Explicitly, for j>=0:
D(3j)=11/5-(6/5)5^{-j},
D(3j+1)=D(3j+2)=11/5-(2/5)5^{-j}.
The density converges to 11/5. The base cubic residue has five singular addresses, but four are dead after one more digit. An unmarked singular histogram would miss this exact sieve.

## Connections
The arity contrast gives an arithmetic counterpart to the 27/125 charts in [affine Smith panels](shannon-27-125-cubic-affine-panel-universal-smith-law.md), and the distinction between two reflected tetrahedra and a central octahedral slab in [cyclic-four seam](shannon-octahedral-slab-dual-symmetry-tower-cyclic-four.md). The moment equation is the centered version of the five-index Clebsch/Petersen Pollock program ([positive affine cube atlas](hadamard-pollock-affine-cubes-and-fcc-prime-shell.md)). It also links to the prior cubic parity lattice ([Cauchy](cauchy-parity-solids-tournament-cube-petersen-routing.md)). In particular 3 and 5 are not interchangeable as numbers of moment slots. The exact density contracts at five, but it is not a proof every target has five positive integral tetrahedral summands. A usable global result would require bounds uniform in the two nonzero moment values and an actual height estimate.
