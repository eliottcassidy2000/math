# Reading a negative Collatz cycle on a positive trajectory

Use the ordinary integer map with odd branch $3x+1$, accelerated from odd integer to odd integer. Zero is fixed in the unaccelerated map. The two open half-lines are invariant. On writing a negative site as $-r$, its new magnitude is $\operatorname{oddpart}(3r-1)$. This is the precise sense in which the number line glues a plus and a minus system at zero. Applying the expression $3x-1$ directly to a negative signed coordinate would instead duplicate the positive plus dynamics. The three known negative odd cycles have magnitude representatives $1,5,17$. [Lagarias, negative cycles](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/html/node8-an.shtml)

## Exactly how many positive integers can follow a negative cycle

Fix a negative odd cycle site $c$. Its one-circuit valuation word is $a_1,\ldots,a_s$, with $A=\sum a_i$. **PROVED.** A positive odd $x$ has exactly this valuation word repeated for its first $k$ circuits (additional agreement is allowed) if and only if
$$x\equiv c\pmod {2^{kA+1}}.$$
At circuit boundaries its actual integer values are
$$x_j=c+(3^s/2^A)^j(x-c),\qquad 0\le j\le k.$$
Indeed two inputs sharing the next valuation $a$ satisfy $x'-c'=3(x-c)/2^a$ after that step. The two odd outputs force their initial difference divisible by $2^{a+1}$. Iteration gives necessity. Conversely the specified depth leaves an even difference after each prefix, giving the same valuation and odd output at every step. Thus for any odd modulus $q$ and any residue $d$, there is exactly one residue class modulo $2^{kA+1}q$ simultaneously having this itinerary and $x-c\equiv d\pmod q$. All sufficiently large positive members work. This quantifies rather than merely compares the two signs. The earlier [−5 obstruction](../collatz_negative_cycle_shadow_20261004.md) and [−17 return cylinders](../collatz_minus17_return_20261003.md) exploit some of these shadows for first-descent problems.

The known triples $(|c|,s,A)$ are $(1,1,1),(5,2,3),(17,7,11)$. All three return multipliers exceed one. For example the positive path $123,185,139,209,157$ follows the negative five-cycle's valuations $(1,2)$ twice. At the circuit boundaries it is $123,139,157$, which reads $4,3,4$ modulo 17. The integer has increased throughout the two complete circuits. This is a real modular return on a positive trajectory; no positive integer cycle is inferred.

## What a Fermat multiplication table measures

For $p=F_j=2^{2^j}+1$ prime and $j\ge1$, write $L=2^j$ and let $\ell$ satisfy $2=3^\ell\bmod p$. By reciprocity 3 is a quadratic nonresidue and hence primitive in the group of order $2^L$. Also $2^L=-1$ shows $\operatorname{ord}_p(2)=2L$, so $v_2(\ell)=L-j-1$. The affine return about $c$ acts on displacements by $\lambda=3^s2^{-A}=3^{s-A\ell}$. Its nonzero-displacement orbits have length $(p-1)/d$, with exactly $d=\gcd(p-1,s-A\ell)$ orbits. The starting residue $c$ has zero displacement. In particular if
$$v_2(s)<v_2(A)+L-j-1,$$
then $d=2^{v_2(s)}$. This recovers a precise part of the cycle's odd-step count. The translation $c$ and the sign of the original map are lost on passing to displacements. The computation extends the [one affine branch formulation of Pépin's test](../fermat_five_pepin_collatz_20261025/PEPIN_COLLATZ.md) to guarded returns of an entire odd itinerary.

| Fermat prime | Orbit length around $-1$ | Around $-5$ | Around $-17$ |
|---:|---:|---:|---:|
| 5 | 2 | 4 | 2 |
| 17 | 16 | 2 | 16 |
| 257 | 256 | 128 | 256 |
| 65,537 | 65,536 | 32,768 | 65,536 |

For every Fermat prime with $j\ge3$ the numbers of orbits are respectively $1,2,1$. The small clocks matter: at 17 the five-cycle gives eight two-element orbits. An ordinary odd prime can behave differently still; at 139 the seven-step multiplier is one because $3^7-2^{11}=139$. At odd moduli, multiplication by $2^{-A}$ is well-defined for a specified word. Picking the correct word from an integer needs the separate power-of-two precision above.

## Every locally transitive tournament on a positive orbit

**PROVED.** Given any labeled locally transitive tournament on $n\ge2$ sites, choose a fixed negative cycle above. There is an integer stride and a bound such that at every larger odd modulus coprime to six, some *positive* ordinary $3x+1$ trajectory realizes this tournament. The sites are consecutive samples spaced by the specified number of complete shadow circuits. Two sampled residues are oriented by the positive half-circle rule of [the reconstruction theorem](ROUND.md). Every pair of distinct residues is comparable at an odd modulus. The sign loss is exact: reflecting all residues takes the tournament to its converse and keeps its cyclic triangles.

Here is a constructive uniform bound. With stride $b$ circuits put $P=3^{sb}$, $Q=2^{Ab}$ and choose $P>2n$. In these three cycles $P>Q$. Every $q$ prime to six satisfying
$$q>\frac{nP(P^{n-1}-Q^{n-1})}{P-2n}$$
works. In particular for the fixed point $-1$ any stride with $3^b>2n$ suffices. The bound concerns a guaranteed construction and can be much larger than a successful individual modulus.

Place equally spaced projective labels at $0,1/(2n),\ldots,(n-1)/(2n)$ on the unit circle and lift each by zero or one half according to the target tournament's signed order. By the circle characterization these target angles $h_i$ represent the required board, with every directed difference at least $1/(2n)$ from either orientation boundary. Their ordering by sample time is arbitrary. Seek phases satisfying $P y_i=Q y_{i+1}\bmod1$. Set the last phase to its target, and proceed backward. The $P$ possible previous phases are $1/P$ apart, so each chosen $y_i$ is within $1/(2P)$ of $h_i$.

Put $k_i=P^i Q^{n-1-i}$. All these phases have the form $y_i=k_i t\bmod1$ for one $t$. Indeed $k_{n-1}y_0=k_0 y_{n-1}$ and $\gcd(k_0,k_{n-1})=1$. Choose integers $u,v$ with $uk_0+vk_{n-1}=1$ and use $t=uy_0+vy_{n-1}$. This works at the two endpoints. At site $i$ the discrepancy is killed by both $Q^i$ and $P^{n-1-i}$ and must vanish. Round $qt$ to an integer $w$. The error in each pairwise difference from the target angles is at most
$$1/P+(k_{n-1}-k_0)/(2q)<1/(2n).$$
All arcs survive. Finally use the congruence theorem to choose positive $x$ shadowing $b(n-1)$ circuits and satisfying $x-c\equiv k_0w\bmod q$. The displacements of its samples are $k_iw$ exactly. This last step supplies an actual integer trajectory for the modular observations. Reading the observations retains directions on the clock while dropping the integer magnitudes, the center's translation and the subsequent itinerary.

**FINITE-EXACT at six sites.** Set $q=65{,}537$, $c=-17$, stride one. The multiplier is $61{,}090\bmod q$. Vary the starting displacement over just $1,\ldots,32768$. The six consecutive circuit snapshots produce **all 3,840 labeled locally transitive tournaments**. There are $5!2^5$ such boards: switching the labeled in-neighbors of site zero to make zero the source gives a unique transitive order, and every choice of switch and order occurs. Their cut tables number 1,920, one per converse pair. The replay constructs a positive start by CRT and performs the actual 35 odd steps for a representative of every one of the 3,840 boards. For comparison the same half-range generates 3,835 boards around $-5$ and 969 around $-1$. These figures use dense finite clocks, not an assumption that trajectories mix.

Run `python3 -B returns_check.py` in this directory. The [constructor and literal replay](returns_check.py) also build 32 multi-order examples using the uniform theorem. The true sign-specific positive basins, the list of all cycles, and the existence of further Fermat primes remain separate open questions.
