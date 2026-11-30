# Degree-eight Kummer pencils with split branches and good reduction at 5 are excluded

**PROVED with exact finite enumeration.** Suppose the two new branch points are rational, the fourth copy is rational, and its Kummer coordinate $P/Q$ has degree eight with good reduction as a degree-eight map at 5. No such pencil exists. The two-prime obstruction forces the two branch points to collide modulo 5. They each map to one of the four branch values of $E_6$, namely $0,6,-6,\infty$. Good reduction preserves equality after reduction, and all four target values are distinct modulo 5. Consequently the two points must hit the same actual marked value. If it is finite, translation by that rational 2-torsion point gives the target coordinate $x\mapsto e+(3e^2-36)/(x-e)$, which has unit determinant at 5 and sends that value to infinity. This justifies the pole normalization at the stated degree. Higher degrees, bad reduction of the pencil itself, and nonsplit branch pairs remain outside this argument.

## The first lift removes 60 of the 84 possibilities

[The finite-field census](level.py) has fourteen pencils at each of six possible collision addresses, with a unique allocation of the four irreducible rational seed factors to the four fibers in each case. Fix one such incidence. Write the four homogeneous forms as $F_j=Q,P,P-6Q,P+6Q$ in this order and $D_j$ for the allocated product of integral seed factors. For $j>0$ the required form is $F_j=c_jD_j H_j^2$. For $j=0$ it is $F_0=c_0D_0 L_1 L_2 H_0^2$ with both linear forms reducing to the collision form $L$ and all scalars units. All square roots modulo 5 are recovered up to a scalar by enumerating homogeneous polynomials of the specified degree.

Lift $P,Q$ by fixing their residues and adding 5 times an unknown coefficient to each of their 18 coordinates. With an arbitrary fixed lift of each square root and scalar, divide the residual difference in the four fiber equations by 5. Its vector of nine coefficients in each fiber gives a joint right-hand side in $\mathbb F_5^{36}$. In a nonpole fiber the first-order changes span $D_jH_j$ times all forms of degree $\deg H_j$. This includes the scalar change because 2 is a unit. For the pole fiber the changes span $D_0L^2H_0$ times all forms of degree $\deg H_0$, together with $D_0LH_0^2$ times all linear forms, from the sum of the independent changes in the two linear factors. Constant unit multipliers do not affect these column spaces. Add the 18 columns for changing $P,Q$, and test the right-hand side by ordinary elimination modulo 5. Solvability is necessary for every rational lift; the test allows coincident poles at this stage.

**FINITE-EXACT.** For each address exactly ten of the fourteen systems are inconsistent. The remaining four all have the same kind of allocation. For some $c\in\{-6,0,6\}$, $W=t^4+ct^2+1$ occupies the pole fiber, while $B=D/W$ occupies a single finite fiber $e\in\{-6,0,6\}$. Both other finite fibers are scalar squares. This observation is what makes a global calculation possible. [Replay the 84 lifts](hensel.py)

## The last 24 possibilities reduce to small rational equations

Normalize the pencil to $P-eQ=B$, since this monic octic divides a form of degree eight. Also $W\mid Q$. Put $S=t^2$, and write $B=(W+n_1 S)(W+n_2 S)$ with $n_i$ the two nonzero differences $e'-c$ for $e'\in\{-6,0,6\}$. Write $k=n_1 n_2$. If the two remaining finite-fiber forms are $B+rQ, B+vQ$, where $r,v$ are the nonzero differences $e-e'$, each must be a rational constant times a square of degree at most four. Modulo $W$ they both equal $kS^2$. We now classify all these quartic roots up to rational scalar.

In the étale algebra $A=\mathbb Q[t]/(W)$, $S$ is invertible. The elements whose square lies in $\mathbb Q^\times$ occupy four rational lines represented by
$$
 1,\quad t-t^{-1},\quad t+t^{-1},\quad (t-t^{-1})(t+t^{-1}).
$$
For $c=0,6$, the algebra is biquadratic: the displayed two generators have squares $-c-2,2-c$, with independent squareclasses, and their sum recovers $2t$. An element with nonzero rational square is sent to itself or its negative by every Galois automorphism, hence belongs to one of the four character lines. For $c=-6$, the two quadratics give $A=\mathbb Q(\sqrt2)\times\mathbb Q(\sqrt2)$. Both components of an element of rational nonzero square must be rational or both rational multiples of $\sqrt2$, and the components agree up to sign. Here $t-t^{-1}$ takes opposite values $2,-2$ in the two components, and $t+t^{-1}$ has square 8, giving the four required lines.

Multiplying those representatives by $S$ and reducing modulo $W$ gives
$$
R_i=S,\ t^3-t,\ t^3+t,\ -ct^2-2,\qquad
R_i^2\equiv k_i S^2\pmod W,\quad k_i=1,-c-2,2-c,c^2-4 .
$$
Therefore each finite square fiber has the form $(k/k_i)(aW+R_i)^2$ for a rational scalar $a$. This includes all possible rational squareclasses of the fiber. For each ordered pair $i,j$ solve
$$
v(k/k_i)(aW+R_i)^2-r(k/k_j)(bW+R_j)^2=(v-r)B .
$$
Divide by $W$, subtract its leading coefficient times $W$, and equate coefficients. These are linear equations in $a,b$ plus a single quadratic equation from that leading coefficient. The exact calculation solves the linear system over $\mathbb Q$. In every nonempty system the remaining solution space has dimension zero or one; in the latter case the quadratic is nonzero and its rational roots are taken exactly. Reconstruct $Q$ from either square equation and require coprimality with $B$.

Across all $3\cdot3\cdot4^2=144$ systems there are exactly eight distinct normalized pencils counted with their $(c,e)$ labels. They are

| $c$ | $e$ | $Q$ |
|---:|---:|---|
| 0 | $\pm6$ | $(2e/3)W H^4$, for $H=1,t$ |
| 6 | $\pm6$ | $-(e/24)W H^4$, for $H=t-1,t+1$ |

In each case the factor after removing $W$ is a scalar times a homogeneous fourth power. For $H=1$ its projective root is infinity with multiplicity four. Thus **none** of these eight rational pencils separates two odd poles. This eliminates the remaining 24 reduction incidences collectively, including any possible very late 5-adic splitting. The normalized local solution for one incidence also appears separately in [the explicit Gaussian lift](LIFT.md).

Run `python3 hensel.py` and `python3 rigid8.py` with SymPy in this directory. The first script asserts the exact census and the form of every surviving allocation. The second solves the 144 rational systems, substitutes every solution back, and checks the complete eight-pencil list against the stated formulas. [Rational algebra replay](rigid8.py)
