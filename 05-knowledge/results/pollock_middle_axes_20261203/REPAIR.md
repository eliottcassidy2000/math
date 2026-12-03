# How many supplied rows can an eight-to-seven repair keep?

Let $O(x)=(2x^3+x)/3$ and $T(x)=x(x+1)(x+2)/6$. Each occurrence in an input diagram may be marked, including repeated lengths. The distribution in the first theorem is uniform on ordered tuples of indices in $[P,2P]$. Replacing each tuple by its sorted diagram gives the same density-one assertion for uniformly sampled multisets, since repeated coordinates have density zero.

**PROVED.** Among the eight-row octahedral inputs with all indices in $[P,2P]$, a proportion tending to one as $P\to\infty$ admit the following repair: *any three specified input rows* can be kept, while the other five are replaced by four positive octahedral rows at exactly the same height. The replacements may depend on the choice of the triple. Among six-row tetrahedral inputs in the same box, a proportion tending to one can keep *any specified input row* and replace the other five by four positive tetrahedral rows. The claims are about diagrams given as input; they give no bound for the largest exceptional height.

## Transferring density from heights to input diagrams

Let $A$ be either shape. Hua's four-positive-or-zero-value density-one theorem, in the residue classes checked in [the five-row note](FIVE.md), implies that the heights missing from the sum of at most four values of $A$ have density zero. The same holds for sums of **exactly four positive** ordinary values: apply Hua to a translate of a suitable polynomial, or use the following direct shift. On $x\ge0$ take $g(x)=36(x+1)^3-(x+1)-35$ or $g(x)=18(x+1)^3+(x+1)-19$. These have $g(0)=0$, are strictly increasing, and adding 35 or 19 returns a positive centered tetrahedron $F(6(x+1))$ or octahedron $O(3(x+1))$. The shifted polynomials have fixed divisor one: modulo 2 and 3 the underlying maps are permutations, while modulo $p\ge5$ a nonconstant cubic cannot be constant on all of $\mathbb F_p$. For the two exceptional moduli in Hua's criterion, translating the variable and output preserves the relevant failure of period 8 modulo 16 and period 3 modulo 9. Thus the same four-value density theorem applies. A constant shift in the target preserves density. [Hua's theorem and its conditions](FIVE.md)

Write $r_5(N)$ for the number of ordered five-index inputs in $[P,2P]$ at height $N$. For either shape,
$$
                    \sum_N r_5(N)^2\ll P^7.
$$
Here the bound has a constant, with no factor $P^\epsilon$. To see this, orthogonality allows the phase polynomial $f(x)=2x^3+x=3O(x)$ or $f(x)=x^3-x=6T(x-1)$, since multiplying both sums by the same integer preserves equality. Dominate the count by a smooth nonnegative weight equal to one on the entire relevant interval and supported after scaling in $[1/2,3]$. Its exponential sum is $S$. Use the major and minor arcs in [the five-row proof](FIVE.md), at scale $P$, with $Q=P^{1-\eta}$ for a fixed small $\eta>0$. On the minor arcs the bound $\sup |S|\ll P^{3/4+\eta/4+\epsilon}$ and the cubic eighth moment $\int |S|^8\ll P^{5+\epsilon}$ give $o(P^7)$ for the tenth moment. The same two differencings apply: $f(x+h)-f(x)$ is divisible by $h$ and the second difference has a fixed nonzero multiple of $hk(2x+h+k)$.

For the major arcs the normalized complete sums satisfy $|q^{-1}S(q,a)|\ll 2^{\omega(q)}q^{-1/2}$. At $p\ge5$ the prime Weil bound and the simple roots of the derivative give the same stationary-phase calculation as for $36x^3-x$. At $3$ both derivatives are units; at $2$ the derivative of $2x^3+x$ is a unit. In these cases all prime powers with exponent at least two vanish by summing last-digit shifts. For $x^3-x$ at $2$, its derivative $3x^2-1$ is never zero modulo four. At modulus $2^h$ for $h\ge4$, sum over shifts by $2^{h-2}$ to get zero. The few remaining small powers cost one absolute constant. The smooth real integral decays faster than any power on this positive band. The tenth moment of the major-arc approximation is bounded by a constant times
$$
 P^{10-3}\sum_{q\ge1}q\,(2^{\omega(q)}q^{-1/2})^{10}\ll P^7.
$$
The Poisson approximation error is negligible as in the linked proof. These estimates establish the claimed second moment.

Let $E$ be the missing four-positive-term heights up to $5A(2P)=O(P^3)$. Cauchy gives
$$
            \sum_{N\in E}r_5(N)\le |E|^{1/2}\Big(\sum r_5^2\Big)^{1/2}=o(P^5).
$$
For a particular choice of three pinned octahedral rows there are $O(P^3)$ assignments of their indices. Apply the bound to the other five, then take the union over the 56 choices. This yields $o(P^8)$ bad inputs. The same calculation over six choices gives $o(P^6)$ bad six-row tetrahedral inputs.

## A boundary for a stronger universal prescription

**PROVED.** Fix any four positive octahedral rows in advance. A positive lower density of target heights admit an eight-positive-row input with these four rows but no seven-slot representation keeping all four. The corresponding assertion holds with two fixed tetrahedral rows in a six-to-five edit.

For either shape $A(i)=c i^3+O(i^2)$, let
$$
 V=\operatorname{vol}\{(x,y,z)\ge0:x^3+y^3+z^3\le1\}=\Gamma(4/3)^3<1 .
$$
The lattice-point Riemann sum gives at most $(V/(6c)+o(1))X$ distinct heights in $[1,X]$ representable in at most three rows. Sorting the three indices divides the leading count by six; repeated indices and zero padding cost $O(X^{2/3})$. The sorted count is an upper bound because different triples may have the same sum. The volume is strictly less than one since it omits a positive-volume corner of the unit cube. Four positive rows cover a density-one set. Consequently the heights in $4A\setminus3A$ have lower density at least $1-V/4$ for octahedra ($c=2/3$), and at least $1-V$ for tetrahedra ($c=1/6$). Translate this set by the fixed marked total. Completing an input takes four rows, whereas keeping those same marks in the shorter layout leaves only three slots. This obstructs a universal four-mark or two-mark prescription. It does not compute the distribution of those failures in the previous box model.
