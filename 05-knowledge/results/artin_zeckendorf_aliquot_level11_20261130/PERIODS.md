# A shortest Zeckendorf word for a level-11 period

The level-11 differential assigns a pair of rational numbers to every path between rational cusps. Give a Zeckendorf digit word a path by multiplying the left and right Farey generators. The resulting inverse problem has a sharp additive solution. Every period in its lattice can be prescribed with at most **12 extra digits** beyond the convex lower bound. Throughout one whole sector the exact minimum is **six times the second period plus 12**. On the unit-spacer tournament ribbon this selects a single disjoint odd-cycle packing with the specified reading.

**Status.** PROVED from the weight-two modular symbol and the finite certificates below. FINITE-EXACT for the normalized symbol values, the 32 elementary circuits, the bounded seed search and the trace at the Mersenne prime. The digital period is an additional observable of one packing. The ordinary count of the whole unit-spacer ribbon is already known to equal a power of 3.

## Local coordinates and what they retain

Use the newform and the specific period normalization of
\[
 f=\eta(z)^2\eta(11z)^2,\qquad E:y^2+y=x^3-x^2-10x-20.
\]
Write $\Phi(r)$ for the plus and minus values on $\{\infty,r\}$ returned by PARI's `msfromell(E)` and `mseval`. For $h\in\Gamma_0(11)$, additivity of paths and invariance of the symbol give $\Phi(hr)=\Phi(h\infty)+\Phi(r)$. The value on a rational path is independent of its Farey subdivision. [Elkies, conductor 11](https://people.math.harvard.edu/~elkies/nature.html#11) · [PARI modular symbols](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html)

Read the digits from most to least significant, with $0=L$ and $1=R$, where
\[
 L=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 R=\begin{pmatrix}1&0\\1&1\end{pmatrix}.
\]
For product $g$ the reading is $\Phi(g\infty)$. Its state is the projective bottom row $(c:d)$ of $g$ modulo 11, represented by $t=d/c$. Left multiplication by $\Gamma_0(11)$ preserves this state and leaves each path increment unchanged. Initially $t=\infty$. The digit 0 sends $t$ to $t+1$ and emits zero. Digit 1 sends $t$ to $t/(1+t)$ and emits the indicated vector. Use projective arithmetic at poles. The source rows are $I$ at infinity and $\left(\begin{smallmatrix}0&-1\\1&t\end{smallmatrix}\right)$ elsewhere.

| $t$ | $\infty$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plus increment | 1/5 | 0 | −1 | −1/2 | 1/2 | 1 | 1 | 1/2 | −1/2 | −1 | 0 | −1/5 |
| minus increment | 0 | 0 | 0 | −1/2 | −1/2 | 0 | 0 | 1/2 | 1/2 | 0 | 0 | 0 |

Every output from a return to $\infty$ belongs to
\[
 \Lambda=\{(x,y):x+y,x-y\in\mathbb Z\}.
\]
The fifths count departures from and returns to $\infty$ and cancel there. Every other increment is already in $\Lambda$. The two loops through state 6 below will generate $\Lambda$ with signed integer coefficients.

There is also a surjectivity statement before fixing the width. Any modular word can be given the same terminal state and pair of readings by a genuine Zeckendorf word beginning with 1 and ending in 0. Both $L^{11}$ and $R^{11}$ act trivially on the states. Their emitted periods vanish from every initial state. Indeed, their conjugates by a representative $g$ belong to $\Gamma_0(11)$ and fix a rational cusp. Substituting that cusp in the cocycle identity shows the period is zero. Hence replace negative powers of either generator by positive powers modulo 11. Insert $L^{11}$ between adjacent $R$'s and after a final $R$. To impose a leading 1, prepend the state- and period-neutral encoding of $R^{11}$ obtained by the same insertions. Since $L,R$ generate $\mathrm{SL}_2(\mathbb Z)$, this realizes the state and reading of every rational cusp. The resulting rational endpoint can change during the replacements.

## The sharp additive bound

Restrict to words beginning with 1, ending with 0, having no adjacent 1s and returning to $\infty$. Let $D_k$ be their readings at exactly $k$ digits, and let $\ell(v)$ be the smallest such width for $v$. The tokens are $0$ and $10$ of costs 1 and 2. They act by permutations of the twelve states. Let $P$ be the convex hull of these five rates, listed in cyclic order.

| State | Repeatable token word | Period per word | Period per digit |
|---:|---|---|---|
| 8 | 10 | $(−1,0)$ | $(−1/2,0)$ |
| 0 | 001010100 | $(0,−1)$ | $(0,−1/9)$ |
| 4 | 10 | $(1,0)$ | $(1/2,0)$ |
| 5 | 010 | $(1/2,1/2)$ | $(1/6,1/6)$ |
| 6 | 010 | $(−1/2,1/2)$ | $(−1/6,1/6)$ |

Put $g(v)=\min\{t\ge0:v\in tP\}$. For **every** $v\in\Lambda$,
\[
                    g(v)\le\ell(v)\le g(v)+12.
\]
All integer widths at least $\ell(v)$ occur, since trailing zeros fix the base state and add zero period. The constant 12 is sharp even on infinitely many nonzero targets.

For the lower bound, decompose a closed walk into elementary directed circuits, retaining lengths and weights. The normalized period is a convex combination of their rates. Starting each elementary circuit at its smallest state and stopping before a vertex repeats enumerates exactly 32 token circuits, including loops. Their exact convex hull is the table above.

For the upper bound, fix two successive rows with periods $u,v$ and lengths $c,d$. In the cone they span, write the target as $a u+b v$ with $a,b\ge0$. Then $g=ca+db$. The determinant of consecutive period vectors, in units of $\operatorname{covol}(\Lambda)=1/2$, is $2,2,1,1,1$. In the first two cones the fractions of $a,b$ are either both zero or both one half. In the other cones both are integers. Clip each integer part to at most one. For the resulting small target find a legal return word visiting a vertex of each circuit whose integer part is one. A cyclic rotation of the corresponding token circuit may then be inserted there arbitrarily often. This restores each removed integer exactly. There are just $8+8+4+4+4=28$ base cases counting cone labels.

[The exact search and target decoder](periods.py) performs a shortest-path search using state, both cumulative periods in tenths, and two flags recording which circuits have been visited. It starts after the required initial token $10$. Each of the five cones has maximum base-case cost minus $ca+db$ equal to 12. The finitely many search witnesses and the insertion argument prove the bound for unbounded targets. Since $P$ has area $1/6$, counting lattice points between $(k-12)P$ and $kP$ gives
\[
                    |D_k|=k^2/3+O(k).
\]
The error follows by covering the boundary of either dilate with $O(k)$ fundamental lattice cells.

## Two compatible cycles give an exact inverse

For $y\ge |x|$ and $(x,y)\in\Lambda$ the shortest width is exactly $6y+12$. One minimal word, in compressed digit notation, is
\[
          10\,0000\ (100)^{y+x}(010)^{y-x}\ 0000\,10 .
\]
After its first six digits the word is at state 6. There $100$ and $010$ return with periods $(1/2,1/2)$ and $(−1/2,1/2)$. The outside twelve digits have net zero period. Thus the numbers of repeats can be read directly from the target, even on the boundary rays.

To see minimality when $y>0$, subtract six times each edge's vertical period from its cost. All elementary cycles have nonnegative resulting cost by the polygon bound. A path with positive vertical period must depart from state 6 or 7 on token $10$. The compulsory opening costs 2 and ends at state 2. The table gives exact shortest residual costs in the twelve-state token graph, using the two edge labels in the first table.

| Required state $s$ | From 2 to $s$ | From $s$ to $\infty$ |
|---:|---:|---:|
| 6 | 4 | 6 |
| 7 | 5 | 5 |

Either visit costs at least $12$ in addition to $6y$. At zero the shortest leading-one return of zero period has length 12 by the same finite seed search. These computations also explain why one can independently move the two coordinates in this cone. The two repeatable circuits have a common state and their periods form a lattice basis. Knowing only their rates would miss both the joining cost and the compatibility.

A second Fibonacci specialization uses $LR=\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$. On the twelve sheets it has two fixed sheets and two five-cycles. The respective period vectors per turn are $(1,0)$, $(−1,0)$, $(0,1)$ and $(0,−1)$. In particular $(LR)^5=\left(\begin{smallmatrix}89&55\\55&34\end{smallmatrix}\right)\in\Gamma_0(11)$ and $\Phi(89/55)=(0,−1)$. Advancing ten Fibonacci steps shifts the minus coordinate by one on the base-sheet ray. The other sheets explain why a single Fibonacci ray misses the plus direction.

## What the attached Artin paper contributes

The attachment is OpenAI's September 2026 preprint *Harmonic heights and the Artin K(π,1) conjecture*. Its §2 uses parabolic cosets and its Lemma 3.1 prescribes harmonic coordinates inside a spherical block by the boundary values. Its claimed general asphericity theorem is not a dependency here. There is a literal group shared by the coset and modular descriptions. In the type-$A_2$ Artin group $B_3$, send the standard generators to $L,R^{-1}$. They obey the braid relation, and $(LR^{-1})^3=-I$. Projectivization kills the central full twist. Indeed, writing $u=aba,v=ab$ in the braid presentation gives $u^2=v^3$, yielding the familiar $C_2*C_3$ after quotienting by the center. The twelve states see the reduction of this action on lines; the period remembers some of what is lost. On a returning word the period is a homomorphism independent of subdivisions. It vanishes on conjugated cusp stabilizers. This last fact is exactly what permits the digit replacements. The finite residual costs above come from shortest paths and use no spherical Cartan inverse.

## Reading a packing on an actual tournament

Use the incoming [ribbon cycle-packing bijection](../zeckendorf_aliquot_permutohedron7_20261130/README.md). On the strongly connected unit-spacer ribbon with $m$ seams, each full uncoloured packing of disjoint directed odd cycles has one no-adjacent-ones address of width $2m-1$. Use the address from high place to low place in our reader. In this orientation the leading-one and trailing-zero restrictions specify the extreme positions. The return-to-base requirement is an additional, explicit test on the packing. Therefore, for odd width $k=2m-1$, $D_k$ is exactly the set of readings of that subfamily of full packings. The tournament has $3^m$ ordinary Hamilton paths even though it has quadratically many distinct based period readings. The area term above counts different readings, not the number of packings in each fibre. This is a common object for the Artin type-A face model, the Hecke period and the aliquot decoder.

## The aliquot sum counts terms in the Hecke correspondence

For $n=11^e m$ with $11\nmid m$ and $r\in\mathbb P^1(\mathbb Q)$ the two signed period coordinates obey
\[
 \sum_{ad=n,\ (a,11)=1}\ \sum_{b=0}^{d-1}
            \Phi\!\left(\frac{ar+b}{d}\right)=a_n\Phi(r).
\]
Indeed the upper-triangular Hecke representatives fix infinity. Integrating their weight-two pullbacks over $\{\infty,r\}$ gives the eigenvalue on the right, including the $U_{11}$ restriction at the bad prime. Reflection permutes $b$ with $-b$ modulo $d$ in the sum (translation by 1 preserves the symbol); the identity holds in both eigencoordinates. Its multiplicity is $11^e\sigma(m)$ because $d$ runs through $11^e$ times the divisors of $m$. The top denominator $d=n$ contributes exactly $n$ paths. The other denominators contribute exactly $11^e s(m)$ paths, where $s(m)=\sigma(m)-m$. At good indices this is the ordinary aliquot sum. These count summands with multiplicity, including possible coincident readings.

Every summand has a legal digit representative with its original state and period by the surjectivity argument. When $n$ is even perfect, $11\nmid n$ by the Euclid–Euler form. The two parts of the correspondence have exactly $n$ summands each. Specializing to $r=89/55$ makes their combined reading $(0,-a_n)$, realized by a single returning digit word. This identifies an additive statistic shared by a Hecke correspondence and one packing.

For $M_p=2^p-1$ prime and odd $p$, put $E_p=2^{p-1}M_p$. Since $a_2=-2$, the roots at 2 are $-1\pm i$. The good-prime recurrence gives
\[
 a_{E_p}=\left(\frac{-2}{p}\right)2^{(p-1)/2}a_{M_p}.
\]
Indeed $a_{2^j}=2^{j/2}\sin(3(j+1)\pi/4)/\sin(3\pi/4)$. The sign for $j=p-1$ is positive at $p\equiv1,3\pmod8$ and negative at $5,7$. Also $a_{E_p}\equiv\sigma(E_p)=2E_p\not\equiv0\pmod5$ by rational 5-torsion and the good-prime Hecke recurrence. Neither 11 nor 5 is a Mersenne prime. This nonvanishing includes the even perfect number 6. [Arithmetic congruence and bad-prime formula](LEVEL.md)

At $p=61$, the exact elliptic trace is $a_{2^{61}-1}=1{,}527{,}552{,}327$. Thus $a_{E_{61}}=-1{,}640{,}196{,}821{,}848{,}424{,}448$. Write $Y=-a_{E_{61}}$. The Hecke correspondence with $2E_{61}$ summands has period $(0,Y)$ and the shortest based digit word for the same period is
\[
                    10\,0000\ (100)^Y(010)^Y\ 0000\,10 .
\]
It has exactly $6Y+12=9{,}841{,}180{,}931{,}090{,}546{,}700$ digits. Append one zero for a full odd-width ribbon address. The least number of seams among based addresses on these unit-spacer ribbons reading $(0,Y)$ is $3Y+7=4{,}920{,}590{,}465{,}545{,}273{,}351$. This is a minimum for the specified observable and address convention. The two ordinary count endpoints at $E_{61}\pm1$ require a different construction.

Run `python3 -B periods.py --target 0 1640196821848424448` in this directory, with PARI/GP installed. It computes the modular symbols, checks the correspondence at all indices 1 through 64 including bad-prime multiples, counts points for the prime trace, derives the polygon and the finite seed and shortest-path bounds, and evaluates the compressed witness by state permutations. For other integer or half-integer targets supply `--target X Y`; an optional `--width K` pads the constructed word with zeros. Outside the upper sector the constructor guarantees the width bound and may return a word longer than the minimum.
