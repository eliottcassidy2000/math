# Two-vertex spectral memory: the missing mixed resolvent

Work over any even palette. Fix a symmetric zero-diagonal edge matrix $B$ on $n$ labels. Write $c=\boldsymbol1$, $R=(tI-B)^{-1}$ and $P$ for the half-characteristic polynomial. Add two labels with incident columns $x,y$ to the old labels and mutual edge color $z$. Put $u_x=x^\top Rc,\ u_y=y^\top Rc$. Then the two-vertex half-polynomial is
$$P_{+2}=P\big[t(1+u_x)(1+u_y)+z+x^\top R y\big].$$
The one-vertex spectra with spokes $x$ and $y$ individually read only $u_x,u_y$ ([Cauchy's formula](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894)). The mixed term $x^\top Ry$ is the additional channel, and its Laurent coefficients are the mixed walk counts $x^\top B^j y$.

**Proof.** Since $B$ is alternating and symmetric, $x^\top B^{2j+1}x=0$ and $x^\top B^{2j}x=(x^\top B^j c)^2$. Thus $t+x^\top Rx=t(1+u_x)^2$, and likewise for $y$. The two-by-two Schur complement in $tI-B_{+2}$ has off-diagonal entries $z+x^\top R y$ and these diagonal entries. Its determinant is the square of the bracket. The total order parity stays unchanged, so injectivity of squaring gives the formula.

## Same old marked polynomial, different two-step law

Over $\mathbb F_2$, take $B_0$ empty or $B_1=C_4$ with the same number of additional isolated labels, any old order $n\ge4$. For both cores $P=t^m$ where $m=\lfloor n/2\rfloor$, and $Bc=0$ so the all-ones annihilator is $M=t$. The individual random-star laws therefore coincide. More strongly, each fixed pair of columns has the same $u_x,u_y$ in both cores: $u_x=(x^\top c)/t$ and similarly for $y$.

For $B_0$ the mixed term has only its $t^{-1}$ coefficient. Therefore $P_{+2}/t^{m-2}$ is a cubic with zero constant term, never irreducible. For $B_1$, use $B_1^2=0$. The constant term of the trimmed cubic is $x^\top B_1 y$. Writing $\alpha_x,\beta_x$ for the sums of the spokes to the two sides of the four-cycle, this equals $\alpha_x\beta_y+\beta_x\alpha_y$. The two group-sum vectors are independent uniform in $\mathbb F_2^2$, so the coefficient is nonzero with probability $3/8$. Conditional on that and on both spokes, the remaining edge $z$ toggles the quadratic coefficient and leaves the linear coefficient fixed. Exactly one of the two resulting cubics is irreducible: they have respective possibilities $t^3+t+1$ and $t^3+t^2+1$ at the two linear coefficients. Thus the probability is **$3/16$** at every old order $n\ge4$ for the padded four-cycle, against zero for the empty core. This proves a two-step obstruction, not just different hidden Jordan shapes.

Direct matching enumeration at $n=4$: among the 512 extensions of each core, the empty core reaches no irreducible cubic, and the four-cycle reaches each irreducible cubic 48 times. An explicit pair of spoke masks is $x=1,y=4$ with $z=0$, using lexicographic old edge mask 30 for $C_4$; it reaches $t^3+t+1$. Cases with the $t^{m-2}$ factor are statements about the trimmed cubic, not irreducibility of the whole polynomial.

## The observed pair is not Markov in the actual nested random process

Reveal one fresh uniformly random binary star at each step and observe the pair $(P,M)$. At order four the two histories below both end at $(t^2,t)$ but distinguish the two cores exactly.

* At orders two and three see $(t,t),(t,t)$. Then the order-three mask was empty, and the final condition $(t^2,t)$ forces the order-four mask to be empty.
* At orders two and three see $(t,t),(t,t^2)$. The order-three mask is the two-edge star with center 2 (zero-based labels). The final condition forces closing it into $C_4$ with bipartition $\{0,1\},\{2,3\}$.

Indeed $M=t$ means all degrees even; the order-four Eulerian masks are empty, triangles, and the three four-cycles, and the middle coefficient of $P$ excludes triangles. Both histories have positive probability. Thus the conditional order-six spectral events above differ even though the current observed state is equal. If the observed pair were Markov, its order-six marginal after two transitions would depend only on that current state.

For $P$ alone, failure occurs earlier: condition on $P_3=t$. Given $P_2=t$, the order-three core is empty or a star with equal probabilities, giving order-four irreducible probability $1/8$. Given $P_2=t+1$, the order-three core is always a star, giving $1/4$. These are random labeled tournament disagreement masks, not the deterministic Rule 30 schedule; they exhibit what a spectral dictionary loses under growth.
