# The entire losing code from one local Petersen circuit

Mark a generator $\zeta$ of a binary norm circle $U$ of order $N=q+1$, with $q=2^m$. A binary cyclic word $u$ occupies the Nim labels $\zeta^j$ at its 1-bits. Its ordinary Nim value is $\sum_j u_j\zeta^j$. Its losing words form the binary Zetterberg code. The *same move type*, translation of one five-label Petersen block, generates **every losing word** for a suitable marked clock at each of the four known prime orders after 3 and at the next two composite Fermat orders. The small local rules admit certificates even when the ring has more than $2^{64}$ positions. [Norm circle and generator markings](NIM-FERMAT.md) · [Petersen shell blocks](PETERSEN-CIRCLES.md) · [Classical code definition](https://reneschoof.github.io/vdvhecke.pdf#page=15)

**PROVED using the finite certificates below.** Let $S$ shift the ring by one site. Use the centered linear cellular automaton
$$
                 A=1+S^{-c}+S^c+S^{-i}+S^i .
$$
It commutes with bitwise complement since the number of taps is odd. Its whole image is the losing code. Each losing configuration has exactly $2^{2m}$ preimages. Prescribing the values on *any* $2m$ consecutive sites of the preimage singles out exactly one of them. The centered rule requires the generator marking certified in the table; an arbitrary reordering by a different circle generator transports the tap positions with it.

| Circle size $N$ | $m$ | Centered radii $c,i$ | Boundary bits $2m$ | Status of the order |
|---:|---:|---:|---:|---|
| 5 | 2 | 2, 1 | 4 | Prime |
| 17 | 4 | 4, 1 | 8 | Prime |
| 257 | 8 | 8, 5 | 16 | Prime |
| 65,537 | 16 | 16, 5 | 32 | Prime |
| 4,294,967,297 | 32 | 33, 7 | 64 | Composite |
| 18,446,744,073,709,551,617 | 64 | 64, 29 | 128 | Composite |

At the initial prime 3 the corresponding rule has three taps $1+S+S^{-1}$ and generates the span of the triangle. At the first composite order the 64 prescribed bits can be provided by an arbitrary binary $8\times8$ board in row-major order. This is a bijection onto the preimages of any one losing configuration. Its cyclic boundary coordinates retain the board bits; chess-line readings and chessboard adjacency specify other observables.

**Proof.** Translate the centered tap positions by $c$ to obtain the polynomial $W=1+X^{c-i}+X^c+X^{c+i}+X^{2c}$. Write $D=X^N+1$. For each row the replay computes $f=\gcd(W,D)$ and certifies that $f$ is irreducible of degree $2m$, and that $\zeta=X\bmod f$ has order exactly $N$. It uses the binary irreducibility criterion $X^{2^{2m}}=X\bmod f$, $\gcd(X^{2^m}-X,f)=1$ because $2m$ is a power of two. For order it checks every prime divisor of $N$ by modular powering; all supplied factorizations are verified by integer division. Even the largest polynomial gcd is computed using $D\bmod W$ by repeated squaring. Its space cost depends on the tap radius rather than the number of sites.

Evaluation $u\mapsto u(\zeta)$ on $\mathbb F_2[X]/(D)$ has kernel the ideal $(f)$, of dimension $N-2m$. The shifted rule multiplies by $W$, whose image is $(f)$ by Bézout. The five exponents are distinct and evaluate to zero, so their labels give a five-block; rotating the cyclic clock gives all shifted copies. For the preimage claim $D$ is squarefree as $N$ is odd, hence $\ker W(S)=\ker f(S)$. A cyclic solution of this latter homogeneous recurrence is uniquely determined by $2m$ consecutive bits because the leading and constant coefficients of $f$ are one. Its nullity is exactly $2m$, so every boundary assignment occurs once. Adding a homogeneous solution gives the statement for an arbitrary losing target. The calculation identifies a set of generating local patterns; it does not require classifying all five-point relations.

## What information is visible inside a rooted ball?

**PROVED.** Let $A$ be any spanning subset of nonzero labels in a binary vector space, with unique sums of distinct unordered pairs. Put $G=\mathrm{Cay}(\langle A\rangle,A)$ and $C=\{u:\sum_{a\in A}u_a a=0\}$. For $r\ge1$, the rooted radius-$r$ ball, up to graph isomorphism, is equivalent to the set $A$ together with all supports in $C$ of size at most $2r+1$, up to a permutation of $A$. Every rooted ball isomorphism is uniquely determined by its action on the neighbors of the root. This is a local statement about simple binary generating labels. Repeated coordinates or a four-point zero sum would destroy the square argument.

To see the forward direction, the neighbors of zero supply the labels. Every simple four-cycle has equal labels on opposite edges, since four distinct labels cannot sum to zero. Any two different consecutive directions determine a unique such square: the other common neighbor uses the same two labels in the opposite order by uniqueness of pair sums. These squares transport the root labels to all edges inside the ball. For an edge $x\to y$ orient from a shallower endpoint (ties arbitrary) and choose a geodesic from zero to $x$. Its distinct directions avoid the label of this last edge; otherwise removing that direction from the geodesic would reach $y$ at smaller distance. Slide the edge back along the geodesic through the unique squares. Every translated proper prefix has distance at most $r$, and $y$ itself is in the ball. Thus a rooted isomorphism preserves all transported labels up to its original permutation. A check of size $t\le2r+1$ is a closed walk from the root using its $t$ distinct labels once; any ordering stays within distance $\lfloor t/2\rfloor$ of zero, since both the prefix and the remaining suffix reach the same vertex. A closed walk with those labels conversely gives the check.

In the reverse direction, every vertex in the ball has an expression of length at most $r$ in labels. Equality of two such expressions is a check of weight at most $2r$, and adjacency is recognized by adjoining one more label, hence a check of weight at most $2r+1$. A permutation preserving these supports therefore gives exactly the asserted ball map.

In the norm circles of the table the weight-five checks alone span the complete code. It follows that **every rooted isomorphism between their radius-two balls at the same rung extends uniquely to the entire graph**: the induced permutation preserves the checks and hence their linear span; it induces the global coordinate symmetry on the quotient. More intrinsically, among codes generated by their checks of weights at most five, the rooted two-ball recovers the full Cayley graph. Without that generation hypothesis the two-ball cannot see additional high-weight relations. For example the ordinary seven-cube and the quotient by its all-ones seven-word have the same rooted two-ball and different orders. [Comparison with Hamming quotients](https://www.math.uwaterloo.ca/~cgodsil/quagmire/QuantumWalks/pdfs/GrfSpc3.pdf#page=315)

The same proof explains why the $K_5$ and $K_{3,3}$ operations appear beyond norm circles. In any such $A$ the three-point checks are pairwise disjoint. Group their three labels, leaving each other label as a singleton. A two-step vertex picks one label from each of two different groups. Inside one group pair the incidence graph on these vertices is the line graph of $K_{i,j}$ with $i,j\in\{1,3\}$. Disjoint supports give exactly the Petersen edges indexed by five-point checks, as in the norm-circle proof. The partial triangle groups are the extra datum needed to apply the two shell relations to arbitrary Sidon labels. [Full shell proof](KURATOWSKI-SHELLS.md)

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/pentad_automata.py` from the root. The generator claim is finite through the displayed orders. The paired-slope criterion on the Berggren tree continues to distinguish prime and composite Fermat rungs; this sparse cellular automaton exists on both.

## The sharp tradeoff survives arbitrary nonlinear local rules

**PROVED.** Consider any translation-equivariant Boolean cellular automaton from the full binary $N$-cycle to itself, whose image is contained in the losing code. Write $r$ for its centered radius and $w$ for the number of essential arguments of its local Boolean function. For the even-$m$ rows of the table, every nonconstant such encoder has $r\ge m$ and $w\ge5$. If $r=m$ and $N>4m$, then the encoder is necessarily affine: up to adding a constant configuration it is precisely the centered linear rule of the minimal polynomial $f$ of the marked generator. If $w=5$ and $5\nmid N$, it is likewise necessarily affine, irrespective of radius.

To prove the bounds flip one input bit. Its output difference is a codeword supported in the translate of the reflected dependency set, hence on at most $w$ sites in an interval of length $2r+1$. The shortest nonzero word has weight five by the pair-sum, triangle and pentad tests. Every codeword supported in such an interval gives a polynomial of degree at most $2r$ divisible by $f$ after a cyclic shift. If $r<m$ all single-bit flips leave the entire output unchanged, which forces constancy on a finite cube.

At $r=m$ each nonzero single-input derivative must equal the unique translated copy of $f$ in the available interval. In particular the two endpoints of that interval toggle together or both stay fixed. Their two Boolean derivatives inspect input neighborhoods whose intersection contains just the flipped input when $N>4m$. Each derivative is independent of that bit. A function measurable in both remaining disjoint sets of unrestricted input variables is constant. Translation invariance and nonconstancy now imply that every flip always adds its translated polynomial $f$. This determines the whole encoder up to its value at the all-zero configuration. For the second rigidity assertion any nonzero derivative must toggle all five potentially affected sites. Their common toggle indicator depends only on the intersection of their input neighborhoods, which at input site $j$ is $j+\operatorname{Stab}(H)$ for the five-element set of offsets $H$. A translation stabilizer has order dividing both 5 and $N$. If $5\nmid N$ its only element is zero, and independence of the flipped bit again forces the indicator constant.

**FINITE-EXACT + PROVED.** Among all markings and all nonconstant Boolean encoders at the first composite order $F_5$, the undominated pairs $(r,w)$ are exactly
$$
                          (32,7),\qquad(33,5).
$$
Each is attained by a linear encoder onto the full code. For radius 32 the minimal polynomial $f$ has degree 64 and is reciprocal because $\zeta^{-1}=\zeta^{2^{32}}$ is a conjugate. Its weight is odd since $f(1)\ne0$. All 31 possible reciprocal five-tap polynomials of that degree fail either irreducibility or the required order in the replay. The seven taps at $0,14,31,32,33,50,64$ give a verified minimal polynomial of full order, attaining $(32,7)$ after recentering. The original five taps of radius 33 attain the other pair. At all four displayed prime orders **and at the second composite order** the table attains the simultaneous lower bounds $(m,5)$. The first composite therefore separates shortest radius from sparsest interaction; the next composite reunites them. The row at $N=5$ need not have nonlinear rigidity, since its entire input ring is contained in the minimal window.

## A local encoder can require an almost antipodal decoder

**PROVED.** Fix a marked rule from the table. Call $D$ a decoder if $A D(y)=y$ for every losing word $y$; outside the code the answers can be arbitrary. Any decoder with centered observation radius $r$, even a nonlinear or site-dependent one, satisfies
$$
         r\ge \max(0,\lfloor N/2\rfloor-m-c+1).
$$
There is a translation-invariant linear decoder with $r\le\lfloor N/2\rfloor-m$. Thus on the first composite ring the radius-33 encoder requires an observation radius of **at least 2,147,483,584** to decode. In any synchronous computation with local input and per-tick communication radius $R$, this also gives the corresponding lower bound on $R$ times the number of ticks, by tracing the inputs an output cell can inspect.

In fact every assignment on an interval of length $N-2m$ extends to a losing word. Its consecutive complement has $2m$ labels forming a basis of the field, by the degree of $\zeta$. They can cancel any prescribed XOR exactly once. If the interval inspected by one coordinate of $AD$ had length $2(r+c)+1\le N-2m$, it would see every bit pattern already on valid code inputs. It would therefore equal that input coordinate on **all** ring words. Applying this at each site would force $AD$ to be the identity on the full cube, whereas the image of $A$ is the proper losing code. This proves the lower bound.

There is an average consequence as well. Even if decoding only asks to minimize the expected number of erroneous output bits, under the same width condition the expected Hamming error on uniformly random **losing** words equals the expected error on all uniform words. Every required interval is uniformly distributed for both experiments by the same unique completion argument (and marginalization to shorter intervals). On all words $AD(y)$ is always losing; the expected error is at least the mean minimum number of unit toggles needed to cancel a uniform syndrome. On the even-$m$ rows this is
$$
  3-\frac{3+2(q+1)+\binom{q+1}{2}}{q^2}\longrightarrow 5/2.
$$
Here the nonzero syndromes outside the first and second shells have distance three by the insertion theorem; at $q=4$ there are none. The bound applies to randomized local decoders with shared randomness independent of the input by conditioning on the random seed. [Exact shell distances](NORM-INSERTIONS.md)

**FINITE-EXACT.** The optimal *linear* decoding radii, in the order of the six rows, are
$$
        0,\quad3,\quad119,\quad32{,}747,\quad2{,}147{,}483{,}616,
        \quad9{,}223{,}372{,}036{,}854{,}775{,}727 .
$$
A linear decoder on the code with each output linear in its observed input patch can be taken translation invariant: sum its cyclic conjugates over all $N$ shifts. The radius is preserved, and $N$ is odd, so the decoded output still equals the input on the code after applying $A$. Write $H=(X^N+1)/f$. A centered decoder supported on $[-r,r]$ then has multiplier $X^{-r}B$ with $\deg B\le2r$. The right-inverse condition is $WB\equiv X^{r+c}\bmod H$, because the code ideal is $(f)$. Since $\gcd(H,W)=1$, an unrestricted decoder always exists. There is a representative of degree less than $N-2m$ for the polynomial $B$ solving this congruence at $r=\lfloor N/2\rfloor-m$, proving the earlier linear upper bound.

For any trial $r$ in this short range put $Q_0=X^{r+c}H^{-1}\bmod W$, using its least-degree representative. The necessary and sufficient condition is
$$
             \deg Q_0\le 2(r+c)-(N-2m).
$$
Indeed $WB=X^{r+c}+HQ$ forces $Q\equiv Q_0\bmod W$ and the displayed degree bound on $Q$. Conversely $Q_0$ gives a valid $B$ of the required degree when the bound holds. The replay computes $H\bmod W$ by reducing $X^N+1$ modulo $Wf$ and then dividing exactly by $f$. All polynomial work stays local in degree even for the radius exceeding $10^{18}$. The explicit upper and lower radii for unrestricted decoders leave a short interval at the larger rungs; the exact computation above concerns linear decoders. At order 257 the unrestricted optimum is now 116, three below the optimal linear radius. At order 17 it is 3 for the original marking. [Quadratic constructions and unrestricted lower certificates](NONLINEAR-DECODERS.md)
