# Matching both coordinates of a prescribed Chan–Pak answer

**PROVED.** Fix $0<\epsilon<1/4$. Let $N=p$ or $7p$ for a sufficiently large prime $p$. Given **any** integer $1\le m\le(\log\log N)^{1/10}$, there are at least $N^{0.629}$ distinct left ports $(h,u)$, each with an exact formal partner $(b,v)$ and an actual partner $(b',v')$ such that
$$
 \begin{aligned}
   hb+2uv &= N,\\
   (b',v') &\equiv (b,v)\pmod m,\\
   |b'-b|+|v'-v| &\le N^{1/4+\epsilon},\\
   J=hb'+2uv' &\equiv N\pmod m,\qquad |J-N|\le N^{3/4+\epsilon}.
 \end{aligned}                                                    \tag{1}
$$
Both **actual** ports are primitive and come from strong tournaments of order $O(\log N)$ with universal content $G=1$. The formal partner is primitive too. The left ports can use pairwise distinct exact formal partners. Heights $J$ need not be distinct. Every fixed modulus, including every fixed simultaneous list of prime powers, is eventually allowed. The rates are asymptotic.

Here $G=\gcd_j (j-1)! f_j$ for $f_j$ ordered nonempty $j$-path covers. A port records the Hamilton count and the number of ordered two-path decompositions in which the first part can be empty and the second starts at a specified root. The [one-edge join with a sink](chan-pak-prime-port-matching.md#a-port-and-a-scale) realizes $J$. The content property concerns the two blocks **before** joining and their possible use as intact blocks in other constructions.

This strengthens the [one-ended matching result](chan-pak-primitive-port-growth.md#from-primitive-ports-to-exact-questions-about-the-second-tournament). It does not prove Chan–Pak. A tournament lifting the second pair's residue and real neighborhood could still miss the pair itself.

## The finite tests and the real box

Use the [156-letter alphabet and its ordinal identities](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word), including its [finite certificate](../04-computation/experiments/chan_pak_primitive_port_growth.py). Denote its fixed equal-composition block parameters by $B,M_0,G_0$ with $\log B/\log M_0>1.258$. Each of the $B$ choices multiplies the two ordinary core counts $(g,f)=(P_C(1),P_C(2))$ by $(G_0,M_0)$, respectively. Here $P_C(t)$ counts covers with $t$ ordered slots allowing empties. Use $\mathcal P=\{5,13,19,23\}$ for the odd primes in $g$ and $\mathcal F=\{17,37,61\}$ for those in $f$, including all guards below. These sets are disjoint.

Enlarge $m$ to $M=\operatorname{lcm}(m,2\cdot3\cdot5\cdot7\cdot13\cdot17\cdot19\cdot23\cdot37\cdot61)$. Write $M=2^a M_P M_F M_*$ according to $\mathcal P,\mathcal F$ and the remaining odd primes. Put $X=\sqrt N$, $A=\max(2,a)$. Constants can absorb the fixed enlargement.

Prescribe a box
$$
       U\le u\le U+W,\qquad y\le h/u\le y+z ,
$$
with $U=X^{1+o(1)}$, $W\le U$, $z\le1$ and the slope interval inside $[1-2^{-A},1]$. We use only boxes with $Wz\ge X^\delta$ for a fixed $\delta>0$. There is a fixed choice of $g$, independent of the tags, before any residues are requested. The following conditions can be prescribed together for the output.

* At $2^a$ take $u\equiv g$, and any odd $h$.
* At $M_P$ take $u\equiv h$ equal to any unit.
* At $M_F$ take arbitrary units $u,h$ independently.
* At $M_*$ take any $u$ and any unit $h$.

We obtain at least $(Wz)^{1.258+\eta}$ distinct primitive ports of strong $G=1$ tournaments for some fixed $\eta>0$ and all sufficiently large $X$. We do not multiply the 63.813% by a port count. That limit uses a different sample space.

### Guards and the word

Use this ordinal core, add the marked apex, then take the converse and root there as in the alphabet proof.

1. Take $t=\lceil\log_2(8/z)\rceil$ tagged singletons. Their contact bits read high first give $P$ and their complemented bits read low first give $Q$. Place the entire dyadic interval $[P/2^t,(P+1)/2^t]$ in the middle half of the required slope interval. Its first $A$ tags are ones.
2. Add $s=(M_P M_F)^2$ tagged singletons. Then take $O(1+\log M)$ fully contacted guards with combined $g$ divisible by $M_P$ and $f$ divisible by $2^a M_F$. Repeating the list $(g_i,f_i)=(65,976),(19,256),(23,272),(23,296)$ suffices. A fully contacted guard has $Q=0$ and $P=f-g$.
3. Use $k$ free block choices, then $r=\lceil k/\sqrt{\log(k+2)}\rceil$ neutral copies of type $(65,976)$ from the [ordinal selector](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md). After these put another fully contacted guard list with $g$ divisible by $M_P$.
4. Complete the core by a transitive suffix with $Q=q$. Denote the $f$ product before the suffix by $F$. Take $k$ maximal such that $F2^l\le W/8$, where $l=\lceil\sqrt{k}\rceil$. Then
$$
              k\log M_0=\log(Wz)+o(\log X),\qquad k\asymp\log X .
$$
Indeed the prefix costs $\log(1/z)+O(1+M^2)$ in $\log F$, the neutral copies and free suffix bits cost $o(k)$, and successive ratios in the maximality test are bounded. This fixes $g$, since a transitive suffix has $g=1$.

Use a complete aligned interval of $2^l$ consecutive positive $q$ with $[qF,(q+1)F]\subset[U,U+W]$. Such an interval exists by the margin 8. Its low $l$ bits are fair, the higher bits fixed, and its leading bit one. Use the shortest suffix for this binary word. Then $u=qF+u_{\rm before}$, so $f/2\le u\le f$. The leading bit means the apex loses to the final chain vertex. At the start it beats the first vertex. Concatenating Hamilton paths of the ordinary blocks gives a spanning cycle through the apex and proves strength. The slope error $O(ng/f)$ for $n=O(k)$ letters from the alphabet proof is $o(z)$.

Write $D$ for all $t+s$ initial singletons. Modulo $2^a M_F$ we have $u=g(1+Q_D)$, since the initial fully contacted guards have $Q=0$. The low $A$ complemented bits vanish. Choose the extra tags to set $Q_D$ to the required value modulo $M_F$ and $P_D\equiv 2^{t+s}-1\bmod M_P$. Indeed among the $s$ positions at least $M_P M_F$ have the same index modulo the order of two modulo $M_P M_F$. Starting these extra tags at one and changing $j$ of the indicated positions to zero adds a fixed unit times $j$ to $Q_D$ and subtracts another fixed unit times $j$ from $P_D$ in the respective rings. The Chinese remainder theorem supplies $j$.

Modulo $M_P$ we now have $u=Fq$ and $h=u$. To check the second identity, cut the word just after the initial guards into $L,R$. Both $g_L,g_R$ vanish here. The ordinal law gives $h=P_L Q_R+S_L T_R$ where $S_L$ counts full paths ending in a contact and $T_R$ those starting outside. We have $P_L=f_L$ by the choice of $P_D$, and $S_L=g_L$ because the final guard is fully contacted. Hence $h=f_L Q_R=u$. Setting $q$ modulo $M_P$ imposes the requested unit.

### A quadratic test with arbitrary exterior

For fixed free blocks and fixed neutral edits let $C$ be everything before the suffix, $T$ the tournament after adding the apex. On the suffix the quadratic coefficients of $P_T(j)$ at two distinct variable sites are precisely $P_C(j)$ times the [one-apex coefficients](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places). Indeed a term needing both sites uses the apex between those sites in one slot. All core vertices in that slot must precede both, and the core can be colored freely into the $j$ slots. All other dependence is at most linear in the suffix bits. Converse preserves every slot count.

Thus for $h$ the coefficient at distance $d\ge1$ is $-g(2^{d-1}+[d=1])$. We need two estimates, uniform in the earlier core.

* For an odd prime $\ell$ outside $\mathcal P\cup\mathcal F$ and sufficiently large, with $l\ge C_0\log\ell$, either simultaneous zero test $(h,P_T(2))$ or $(h,u)$ modulo $\ell$ costs at most $\ell^{-2}+O(e^{-c_0 l})$. For the first use the [two-slot filter proof](chan-pak-universal-content-density.md#two-slots-suffice-for-the-moving-tail). Its Cauchy–Schwarz difference removes arbitrary linear terms from the test coefficients. The two coefficients are rescaled by units $g,F$. For the second use its pure $h$ case with an arbitrary linear phase, or, if the frequency sees only $u$, a geometric sum over consecutive $q$.
* Suppose a character tests $h$ at modulus dividing $2^a L$, where $L$ is odd, coprime to $g$, and $2^a L=k^{o(1)}$. The distribution of $h$ on odd classes is uniform up to an absolute error $\exp(-k^{1/2-o(1)})$, jointly with $q$ modulo any odd $D'=k^{o(1)}$.

For the second estimate express the dyadic character through $(h-1)/2$. Choose repeated adjacent pairs (test then pivot) with spacing between starts a multiple of $\varphi(L)$ exceeding $a+4$, of size $k^{o(1)}$. Freeze unused bits, square by Cauchy–Schwarz and difference the pivots as in the two-slot proof. Denote the pivot differences by $\Delta_i$. In the odd component of each test coefficient the multiplier of its own pivot is $-2g$, of a later pivot $-g$, and of an earlier pivot $-g/4$. In the dyadic component for $(h-1)/2$ only the own pivot survives with multiplier $-g$. Thus when $\Delta_i=0,\Delta_{i+1}=1$ two successive test coefficients differ by a unit times the height frequency at each active component. Distinct primary denominators cannot cancel. At least one cosine in this pair contracts by $\gg(2^a L)^{-2}$. These sufficient events are independent with probability $1/8$ on disjoint pairs. There are $k^{1/2-o(1)}$ such pairs. This proves the estimate after taking square roots and Fourier inversion. Frequencies seeing only $q$ cost $O(D'2^{-l})$ by interval counting. The proof allows any additional linear term before differencing.

### Two sieves on the same words

Put $R_0=C M^4$ for a sufficiently large absolute constant $C$. At primes $\ell\le R_0$ not dividing $M$ require $h\not\equiv0\bmod\ell$. At primes dividing $M$ impose the requested congruences. Outside $2 M_F$ the test on $u$ is a test on $q$ since $F$ is a unit. At $M_P$ the height equation is already automatic. The odd modulus for the remaining height tests is coprime to $g$. All combined moduli in the second estimate are at most
$$
           M\exp(O(R_0\log R_0))=k^{o(1)} .
$$
For every fixed word before the suffix the probability of success is at least
$$
   \gg M^{-2}\prod_{3\le j\le R_0,\ j\ {\rm odd}}(1-1/j)
             \gg M^{-2}R_0^{-1/2} .
$$
The last inequality follows by summing the log and using convergence of the reciprocal squares. This lower bound also holds on averaging over the $r+1$ possible numbers of neutral edits.

The first estimate costs $O(1/R_0)+o(k^{-1})$ in total for the two bad events at primes from $R_0$ through $k^2$. Choose $C$ large enough that this is less than half the preceding lower bound. This removes all possible primes of $G(T)$, since $G(T)$ divides $h$, $P_T(2)$ and the factorial product coming from all singleton paths, and $|T|=O(k)$. It also excludes small prime factors of $\gcd(h,u)$.

For the remaining primes of $u$, fix the suffix. Changing $j$ neutral copies subtracts $2jg/65$ from $h$ while keeping $u$ fixed. This step is invertible at every prime $>k^2$. Since $\log u=O(k)$ there are $O(k/\log k)$ such divisors. The **unconditional** fraction lost over $j=0,\ldots,r$ is at most
$$
     O\left(\frac{k}{\log k}\left(\frac1{k^2}+\frac1{r+1}\right)\right)
       =O(1/\sqrt{\log k})=o(M^{-4}).
$$
The last comparison uses $M=O((\log k)^{1/10})$. There is no assertion that a neutral edit preserves the small-prime tests. We bounded the two failures on the very same product of choices.

Consequently **each** of the $B^k$ middle words admits a suffix and edit count satisfying everything. Equality of final ports would recover $q=\lfloor(u-1)/F\rfloor$. The [two-reading decoder](chan-pak-primitive-port-growth.md#why-the-resulting-ports-are-different) applies verbatim since the neutral string still separates the varying part from the final boundary. In particular its error after removing a common prefix is $O(k(65/976)^r)$. This proves the box assertion.

## Starting at the exact answer

Take $X/(100M)\le u\le X/(50M)$ and the middle half of the slope interval $[1-2^{-A},1]$. Ask for $h=1\bmod M$ and $u=1$ modulo the odd part of $M$. This is compatible with the box conditions. The actual number of left ports is at least $X^{1.258}$ by the strict power margin.

For the desired right side use a box of sizes $W=X^{1/2+\epsilon}$ and $z=X^{-1/2+\epsilon}/M$ in the coordinates $v,b/v$. Its product $Wz$ grows as a positive power. Its guard product $g'$ is independent of the center. We will place its lower edges at the formal answer.

First choose right residues satisfying $hb+2uv=N\bmod M$.

* At $2^a$ prescribe $v=g'$ and solve for the odd $b$.
* At $M_P$ set $b=v=N/3$ in the residue ring. This is a unit for both target families once $p>23$.
* At all other odd prime powers of $M$ choose a unit $v$ for which $N-2uv$ is a unit and solve for $b$. At most one nonzero residue is forbidden at each prime, even at seven.

There is a point on the **integer** line in these classes. Indeed $\gcd(h,2u)=1$, so from any representatives we can solve for two corrections in multiples of $M$ by Bézout. All solutions in the classes differ by multiples of $M(2u,-h)$. At slope $t=b/v$ the coordinates must be
$$
               v=\frac N{2u+ht},\qquad b=\frac{Nt}{2u+ht}.
$$
Let $t$ run in the middle half of $[1-2^{-A},1]$. In units of the step $2Mu$ the length of the $b$ interval is at least $2^{-A-1}N/(9Mu^2)>2$. Here $2^A\le2M$. Thus a positive integral point in the required classes exists, with $v\asymp MX$. Its gcd divides $N$, cannot contain $p$ by size, and cannot contain seven since $v$ is a unit there. The right port determines $h$ modulo $2v$ and then $u$ exactly, so these formal partners are distinct.

Apply the box result to this right port. The slope interval fits by the margin in $t$. Coordinate errors are $O(W+MXz)=O(X^{1/2+\epsilon})$, and the resulting integer height error is $O(X^{3/2+\epsilon}/M)$. Absorbing constants proves (1).

## The secondary obstruction is an integer

In this one-sided box the only way to obtain $J=N$ is to hit the corner itself. Therefore it helps to recenter the box, or search along the full line. Write $b'=b+mi$, $v'=v+mj$. The exact remaining quotient is
$$
                      Q=(J-N)/m=hi+2uj.
$$
All its zeros have $(i,j)=s(2u,-h)$ for integral $s$. In a box of coordinate radius $o(mu)$ only $s=0$ is possible. This holds for the radius in (1). There is a comparable result below the target by using the opposite corner. Exact equality still needs one common pair. In particular the tempting multiplication of positive local probabilities would be unjustified.

A useful prediction from [the comparator's challenge](https://github.com/elliotglazer/diophantine-z-q/blob/main/comparator/challenge.lean) is that auxiliary solutions should be bound to **one input**. Its rational witnesses project to the integers. Integrality of $Q$ alone here is automatic. A sound finite comparator for a proposed bound $n$ on each rooted block uses the arc variables as bits, directed path recursions on subsets, and two integer residuals $r_1=b'-b,r_2=v'-v$. Over the rationals force each bit by $x(x-1)=0$, and every auxiliary addition or multiplication by its defining equation. With separate product wires, the sum of squares of the gate residuals and $r_1,r_2$ is a polynomial of degree at most four. At a zero the recursions determine the counts uniquely. This compares the corner exactly. Permitting arbitrary coordinate pairs on the line instead requires only the final residual $hb'+2uv'-N$. Neither encoding guarantees existence of a rational zero. See the [solution](https://github.com/elliotglazer/diophantine-z-q/blob/main/comparator/solution.lean) and the project's [distinction between the formal bound and explicit quartics](https://github.com/elliotglazer/diophantine-z-q#formal-proof-in-lean).

The relevant analogy with Crowley, Grant and Upmeier, [*Thom's theorem on realizability of six-dimensional homology*, Theorem 1.2](https://arxiv.org/abs/2612.26209), is a second obstruction on the choice of lift. In codimensions three and four their mod-three lift and Steenrod-square condition are imposed on one class. Changing the first lift changes the second test in a specified image. Here the change in the quotient is the integer linear form above. Arbitrary integer changes have image all of $\mathbb Z$ by primitivity. **Tournament** changes are a constrained set, without any established closure under subtraction. No topological vanishing theorem is invoked.

## Finite exact hits with both content certificates

Run `python3 -B 04-computation/experiments/chan_pak_prescribed_answer.py` with nauty's `gentourng` on the path. The [checker](../04-computation/experiments/chan_pak_prescribed_answer.py) first tests the suffix quadratic identity at one and two slots for every contact set on a directed triangle with a five-site suffix, every pair of suffix sites and every freezing of the other three sites. Independently enumerate all strong tournaments through eight vertices and all roots, insisting on $\gcd(h,P_T(2))=1$ (sufficient for $G=1$) and $\gcd(h,u)=1$. The library has 23,054 distinct ports. Restrict both sides to $0.46\sqrt N\le u\le0.80\sqrt N$ and $h/u\ge1/2$. This finite test uses the earlier symmetric box so that $|J-N|<N$ throughout. Directed matches at quotient zero are

| $p$ | matches for $p$ | matches for $7p$ |
|---:|---:|---:|
| 1009 | 4 | 8 |
| 10007 | 10 | 44 |
| 100003 | 56 | 196 |
| 1000003 | 202 | 0 |

The zero is a failure of this finite library. Adding the two nine-vertex rooted tournaments encoded in the checker gives
$$
          7000021=1319\cdot811+2\cdot2062\cdot1438 .
$$
Besides the arithmetic check, the script constructs the 19-vertex tournament and counts its Hamilton paths directly by subset recursion. It does the same for the first match in every nonempty cell. No assertion of minimal order follows.

## Other operations

* [Condition on a prescribed join](chan-pak-conditioned-bridge.md) before computing a density. This permits a much faster growing modulus, at the cost of a different height guarantee.
* [Four independent gaps](chan-pak-four-gap-lift.md) give unit gain and sevenfold multiplication simultaneously. The resulting first moment counts actual distinct lower tournaments but permits missing heights.
* [Pascal tilings and Gilbreath](chan-pak-pascal-tiling-cuts.md) give a sharp warning about imposing a global gluing condition on a high-entropy family. Every cut decodes the marked tiling, yet pure Rule 90 forces a one-apex block into a rigid family that misses the entire sevenfold lane.

## Three exact coordinates and every binary class of the last error

**PROVED.** There is a second, asymmetric conclusion using the concurrent [prescribed-partner theorem, ``1–3](chan-pak-prescribed-partner-density.md). It measures multiplicity at a remaining integer, and also explains why an entropy argument based on cardinalities alone can fail.

Fix $0<\alpha<1/3$. Write $Y=N^\alpha$ and $D=2^{\lfloor(1-3\alpha)\log_2(N)/16\rfloor}$. For **each** $r\bmod D$ and either sign, there are
$$
                     \gg \frac{N}{Y^{0.742}D^2}                 \tag{2}
$$
distinct ordered pairs of actual ports $(h,u),(b,v)$ with the following properties:
$$
 \begin{gathered}
    hb_0+2uv=N,\quad b=b_0+2j,\quad j\equiv r\bmod D,\qquad
             0<|j|\ll N/(YD),\\
                  H_{\rm joined}=N+2hj.
 \end{gathered}
$$
Here $(b_0,v)$ is a primitive formal port. Both actual tournaments are strong, on $O(\log N)$ vertices, with $G=1$. The actual left port is primitive. This alternative does not require actual right primitivity. The sign is that of $j$. A centered family with the same bound and no sign restriction can instead leave zero in the permitted interval.

**Proof.** Use our box construction at scale $Y$ with $Y/2\le u\le Y$, a fixed slope interval in $(3/4,1)$ and a fixed auxiliary modulus (take $m=1$). This gives at least $Y^{1.258}$ distinct left ports. Use the prescribed-partner proof for each, replacing its dyadic condition by
$$
       h(b-1)/2+uv\equiv (N-h)/2+hr\pmod D .
$$
On the exact progression for $v$ this is precisely the desired condition on $j$. The change multiplies each dyadic Fourier term by a constant of modulus one. The zero frequency, absolute error bounds and prime-support law are unchanged. In particular a proportion tending uniformly to $0.638130016\ldots$ has $G=1$. This application counts distinct $v$ because the binary word is fixed by $v$ with its last bit zero.

Use simultaneously the dyadic centers in $[0.70,0.80]$ separated by $8/D$. At center $c$ use the interval starting at $N/(2u+ch)$ with relative length $1/(100D)$ and shift the low-bit slope cell to $[c+1/D,c+2/D]$ or $[c-2/D,c-1/D]$ exactly as in the prescribed-partner proof. In the centered version shift the real center to $c+1/(2D)$ and use the cell starting at $c$. The $v$ intervals are disjoint for each left port since $h/u\ge1/2$. The estimates there are uniform in these choices of exterior bits. Thus there are $\gg D$ disjoint supplies of $\gg N/(Y^2D^3)$ choices per left port, proving (2).

**How much entropy remains?** On the uniform set counted in (2) put $Z=(j-r)/D$, $0\le r<D$. There are $O(N/(YD^2))$ possible integers $Z$. Consequently the conditional Shannon entropy of the ordered port pair given $Z$ is at least
$$
                   0.258\log Y-O(1)
$$
in nats. At $\alpha=1/4$ some individual quotient in **each** binary class has $\gg N^{0.0645}$ distinct witnesses, even with the sign prescribed. This does not give those witnesses to $j=0$. In fact the two sign-restricted families satisfy the same surplus while deliberately excluding zero. They are explicit counterexamples to that inference. Nor is a common $j$ a common height unless $h$ is also fixed.

The [slope budget in `4](chan-pak-prescribed-partner-density.md#4-a-necessary-amount-of-variation-in-the-real-slope) addresses a library with boundedly many left heights per $u$ and too few slope centers. Here the left box already supplies $\gg Y^{0.258}$ heights per $u$ **on average** and we use order $D$ centers. Thus neither sparsity restriction is needed for this multiplicity result. A lower bound at one specified integer in the centered family is still missing.

## A complete finite comparator for Chan–Pak itself

**PROVED.** The size restriction in the earlier comparator can be removed for the unrestricted spectrum. For any positive integer $T$ put
$$
          n=\max(1,\lfloor 3(T-1)/2\rfloor).
$$
One integer polynomial of degree at most four with $\binom n2+n2^{n-1}$ auxiliary variables and input $t$ has a rational zero above $t\in[1,T]$ precisely when $t$ is a tournament height. No integrality theorem about general rational variables is required.

Indeed delete the singleton strong components of a realizing tournament. Its count is unchanged by multiplicativity. Every remaining vertex lies in a directed triangle. In a nonsingleton strong component the out-neighbors cannot all lose to the in-neighbors of the vertex, since then the out-neighbors have no exit. One edge from the former to the latter supplies the triangle. The [odd-cycle collection formula](../05-knowledge/results/chanpak_moving_root_and_module_interfaces_20261128/README.md#4-an-exact-module-substitution-interface-and-a-no-go-result-for-scalar-gadgets) gives at least $1+2c$ paths for $c$ triangles by retaining just the empty collection and single triangles. Thus at most $3c\le3(t-1)/2$ vertices remain. Pad to $n$ with successive sinks, including the all-transitive case.

Use variables $a_{ij}$ for $i<j$ and write $a_{ji}=1-a_{ij}$. For every nonempty subset $S$ and $i\in S$ introduce $x_{S,i}$. Sum the squares of the residuals
$$
 a_{ij}(1-a_{ij}),\qquad
 x_{\{i\},i}-1,\qquad
 x_{S,i}-\sum_{j\in S\setminus\{i\}}a_{ij}x_{S\setminus\{i\},j}\quad(|S|>1),
 \qquad \sum_i x_{[n],i}-t.
$$
A rational zero forces the bits and then the full path counts by increasing subset size. The reverse implication uses the realizing tournament itself. This gives an exact finite test at any requested bound, with exponentially many variables in that bound. Unlike the project's uniform definition of the integers this is a family of polynomials. The finite test does not supply zeros for all allowed inputs.

The same residuals describe what is lost by reducing modulo two. At that place an even number of violated square tests can cancel in the sum. For a concrete comparison with the metagraph see the [spine-face calculation](chan-pak-rule90-spine-faces.md), which distinguishes parity from the integer two-unit gain.
