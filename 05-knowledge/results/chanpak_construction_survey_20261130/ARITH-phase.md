# Exact inversion, simultaneous residues and memory in two transitive ports

**PROVED with a finite coefficient census.** Let $S$ be the set of even integers $M$ for which the two-port construction below gives a physical one-arc flip with Hamilton path counts $M-1,M+1$. Allow both transitive block widths to grow without bound. For ordinary cores of size at most six,

$$
 \#\{M\in S:M\le X\}=\frac{93}{2}\log_2 X+O(1).
$$

There is an exact inverse for any proposed midpoint. Modulo 120 every even residue occurs. Modulo 252 the only missing even residues are 64 and 104. With $E_p=2^{p-1}(2^p-1)$, the first of these excludes $E_{61}$. A second wheel, modulo 1440, excludes $E_p$ for **every prime exponent $p\ge7$**. These are restrictions on the specified physical construction. At seven ordinary vertices there are $\Theta((\log X)^2)$ admissible midpoints up to $X$, with a simultaneous lift through both modular obstructions. The exact closest midpoint to $E_p$ over cores through seven vertices is still $E_p-2^{p-2}$ for **every integer $p\ge9$**. The existence of an unrestricted single-arc flip between $E_{61}-1$ and $E_{61}+1$ remains open.

## Construction and inverse

Fix ordinary vertices $0,\ldots,m-1$ with $1\le m\le6$ and any tournament on them. Attach a transitive block of width $u\ge1$ whose only ordinary out-neighbor is $r$, and a transitive block of width $v\ge1$ whose only ordinary in-neighbor is $s$. The second block beats the first. Flip one ordinary arc while keeping both markings and widths fixed. Relabeling permits $r=0$ and $s=0$ or $1$. Paths can visit each block at most twice. Inherited path coefficients therefore give a bilinear polynomial in the dyadic variables $U=2^u,V=2^v$ for each endpoint. The earlier calculation optimized an absolute error at the Euclid numbers. Here the inverse determines every admissible midpoint in the whole family. [Port construction and coefficient evaluator](../seven_path_fifteen_choices_20261130/PORTS.md)

Write the difference of endpoint polynomials minus the desired signed gain $\pm2$ as $cUV+aU+bV+d$. For $c\ne0$ the factorization

$$
 (cU+b)(cV+a)=ab-cd
$$

gives finitely many divisor pairs or a union of coordinate lines when the right side vanishes. If $c=0$ and $a,b,d\ne0$, at least one width is at most $v_2(d)$. For $c=d=0$, two nonzero slopes can give a diagonal $v-u=j$ only when $-a/b=2^j$. Zero slopes give the remaining axis and whole-plane cases. On an axis or diagonal the midpoint has the form

$$
 Q(2^k)=A4^k+B2^k+C,\qquad k\ge0 .
$$

**FINITE-EXACT.** The only midpoint polynomials on unrestricted planes, up to swapping the widths, are $2,4,6V,9V-2,12V$. Thus every plane already has a unary description. The census produces 207 distinct point entries, 39 nonconstant affine polynomials and 47 genuine quadratics. The entries describe a union and may overlap. For each retained polynomial the program records a core mask, a flip and two affine width functions of $k$.

Test membership by looking up the point entries, then solving $At^2+Bt+C=M$ on every ray. For $A\ne0$ require $B^2+4A(M-C)$ to be a nonnegative square and one integral root to be a positive power of two, including $1$. For $A=0$ test $(M-C)/B$ directly. For example the inverse of $2{,}098{,}688$ returns the transitive four-vertex core, $r=0,s=1$, widths $(10,9)$ and reversal of $0\to3$. Its two endpoint counts are $2{,}098{,}687$ and $2{,}098{,}689$. This example is on the whole ray $32\cdot4^k+6\cdot2^k$.

## Five ways to change the midpoint without changing the gain

**FINITE-EXACT.** Allow arbitrary tournaments as the two modules, with profile pairs $(h,q),(k,r)$ as defined in the [quadratic norm inverse](FLANKS.md). Set
$$
 w=(hk,\ 2(q-h)k,\ 2h(r-k),\ 4(q-h)(r-k)).
$$
These are the four independent formal bilinear readings for one or two visits to each module. The same signed half-gain $g=hk+hr-2qk$ occurs exactly when the raw endpoint coefficient difference is $(0,-2,1,0)$, after reversing the flip or exchanging the modules if necessary. Scan all core polynomials through six ordinary vertices with this difference. The five resulting forms below are exhaustive as formal identities. Numerical coincidences on a specified pair of modules can also occur for other differences. The representative columns are the ordinary core size, backward-edge mask, entry $s$ and ordinary bit to reverse, with $r=0$ for the marked exit as in the core construction.

| Coefficients of $2M$ against $w$ | Representative | $M$ at $(91,628;5,64)$ |
| --- | --- | ---: |
| $(18,12,9,8)$ | $(3,0,0,0)$ | 591,564 |
| $(30,20,11,8)$ | $(4,0,1,1)$ | 626,512 |
| $(142,102,75,64)$ | $(5,65,0,8)$ | 4,764,274 |
| $(234,166,85,64)$ | $(6,2050,1,13)$ | 5,010,734 |
| $(586,350,305,178)$ | $(6,2224,1,10)$ | 13,989,758 |

At this profile $g=-1$. Each representative takes $M+1$ to $M-1$ by one ordinary arc reversal. The first three pairs have orders 16, 17, 18 respectively, and the last two have order 19. Thus the choice of external core gives five different absolute placements for the same two physical receivers and the same signed gain.

## A criterion for every finite library of ordinary cores

**PROVED.** Enlarge the library to any fixed finite collection of cores and markings, with arbitrary positive transitive widths. The midpoint spectrum has at most $O((\log X)^2)$ values up to $X$. It has order $\Theta((\log X)^2)$ **if and only if** some gain polynomial is identically $+2$ or $-2$ on the entire width plane and its midpoint polynomial has at least two nonzero coefficients among $UV,U,V$. Otherwise the count is $O(\log X)$. An infinite spectrum in this latter case has order $\Theta(\log X)$.

The gain factorization applies to every pair of core profiles. Off the unrestricted planes, each component is an isolated point or a unary dyadic polynomial. On a plane, a single nonconstant monomial uses only $u$, $v$ or $u+v$. For the general upper bound, the counts have nonnegative coefficients in $U-2,V-2$. Whenever both widths exceed one, each active width is bounded by $O(\log X)$ for a count at most $X+1$. A width-one boundary contributes a unary family. Widths on which a count is independent can be fixed arbitrarily on a plane of constant gain.

For the matching lower bound, consider a plane $cUV+aU+bV+d$. If $c\ne0$ and $a\ne0$, take $3L\le u\le4L$ and $L\le v\le2L$. For large $L$ the leading term $c2^{u+v}$ determines $u+v$ uniquely, since the relative error tends to zero uniformly and consecutive candidates have ratio two. Subtract it. The leading remainder $a2^u$ now determines $u$ the same way, and hence determines $v$. For $c\ne0$, $a=0$, $b\ne0$, exchange the coordinates. For $c=0$ and $ab\ne0$ recover $u$ and $v$ in order from $a2^u+b2^v+d$. This produces at least $L^2$ distinct midpoints of size $O(2^{6L})$ for every sufficiently large $L$. Taking $L$ just below $(\log_2 X)/6$ gives the claimed bound.

Thus a new core increases the growth order exactly when the same flip survives at *all* widths and at least two of those three monomials survive in the common height. **Seven is the first ordinary-core size where the growth order doubles in logarithmic scale.** Two explicit cores have the following respective midpoint on every width pair and signed gain $+2$.

| $(m,\mathrm{mask},s,\mathrm{bit})$ | Midpoint in $U,V$ | Compressed counts before the flip |
| --- | --- | --- |
| $(7,11628,0,8)$ | $320UV-191U-158V+170$ | $(751,449,482,320)$ |
| $(7,25879,1,19)$ | $115UV+20U+26V-4$ | $(547,250,256,115)$ |

In each case the flip adds two to just the first compressed coefficient. Four small subset-DP evaluations per endpoint verify the displayed polynomials for every positive width pair. Each seven-core witness individually supplies $\Theta((\log X)^2)$ distinct midpoints. The census through six proves minimality. The exponent increases from one to two, and the density is still zero.

A different seven-core flip already defeats *both* modular obstructions below at once. With mask 18233, entry 1 and bit 19, the coefficient vectors are $(773,366,430,205)$ and $(779,374,426,205)$. At widths $(4,5)$ they give **104,897 to 104,895**. Its midpoint satisfies $104896\equiv E_{61}\pmod{10080}$, where $10080=\operatorname{lcm}(252,1440)$. This is a physical simultaneous lift with 16 total vertices. The all-width calculation below determines the corresponding integer optimum.

## The exact integer optimum across all exponents and seven ordinary vertices

**PROVED with a finite coefficient census.** For $2\le p\le8$, the closest signed errors $M-E_p$ over all cores through seven are respectively
$$
   -2,\quad 0,\quad 0,\quad 0,\quad 0,\quad -4,\quad +60
$$
with the lower midpoint chosen in a tie. For every $p\ge9$ the unique nearest *value* is $E_p-2^{p-2}$. At exponent 61 one seven-core witness has mask 254, entry 1, bit 7 and widths $(57,59)$. In particular, seven ordinary vertices remove the combined modular obstruction and double the growth exponent without reducing the optimal square-root error at any $p\ge9$ below $2^{p-2}$.

The coefficient census fixes the exit at 0. Permuting the other six vertices for equal contacts, or the remaining five for distinct contacts, gives 3,040 and 17,824 core orbits. For every representative reverse each of its 21 arcs and use the orbit table to look up the neighbor. There are 20,378 distinct endpoint polynomials at size seven. The dyadic factorization gives 1,305 isolated point entries, 254 unary polynomial entries and 39 oriented full-plane polynomials at that size, before overlap. After dropping planes with at most one surviving monomial, and identifying exchanges, precisely the two displayed planes remain. Among the 22,119 distinct endpoint polynomials in the complete library through seven **neither individual endpoint** $E_{61}-1,E_{61}+1$ occurs at any transitive widths. Test this directly by fixing the first width through 122 and solving the linear equation for the other dyadic power. Any active width above 122 would already contribute more than either target in the nonnegative run-count formula. An inactive width can be set to one.

For $9\le p\le127$ the certificate minimizes over the points, all increasing unary rays, and each plane. At fixed $U$, only the two allowed values of $V$ neighboring the real solution can minimize the distance. Both planes increase in both variables, so stop increasing $U$ when the value at $V=2$ exceeds the current upper bound. The finite interval includes the endpoint opposite the exhibited optimum in every tie check.

For $p\ge128$ put $L=2^p$ and call a midpoint competitive when its error is at most $L/4$. Then
$$
 L^2/2-3L/4\ \le M\le\ L^2/2-L/4.
$$
On either genuine plane, if both widths are at least ten, the main term $cUV$ has relative error less than $1/100$ in the midpoint. A competitive midpoint would therefore require $cUV/(L^2/2)$ to lie between $0.98$ and $1.02$. This is impossible for $c=115$ or $320$, since the ratio is a dyadic shift of $c$. Fixing either width from one through nine leaves just another affine ray.

After taking these affine specializations the certificate bounds every isolated point and every absolute coefficient of $Q(t)=At^2+Bt+C$ by $K=2^{20}$, with $t$ a power of two. An affine ray with positive slope can compete only for $t\ge L^2/(4K)$. Therefore $t/L^2$ has dyadic denominator at most $4K$. Unless $Bt=L^2/2$, the mismatch is at least $L^2/(4K)$, larger than $|C|+3L/4$. Exact leading equality itself leaves an error at least $L/2-|C|>L/4$.

For a positive quadratic coefficient, competitiveness forces $L/2^{20}<t<2L$. Outside this interval use $Q(t)\le Kt^2+Kt+K$ at the lower end or $Q(t)\ge t^2-Kt-K$ at the upper end. Hence the denominator of $(t/L)^2$ divides $2^{40}$. Unless $At^2=L^2/2$, the leading mismatch is at least $L^2/2^{40}$ and dominates $|B|t+|C|+3L/4$. With leading equality put $t=2^{-j}L$ and $A=2^{2j-1}$. The error is $(1/2+B2^{-j})L+C$. A normalized slope exceeding $1/4$ in absolute value exceeds it by at least $2^{-20}$, which dominates $|C|/L$. Across every surviving ray the only competitive slope and constant are $(-1/4,0)$. The explicit four-core construction attains this value at every exponent in the claimed range. [Seven-core orbit driver](ARITH-seven.cpp) · [Integer and asymptotic certificate](ARITH-seven.py)

## Which local choices glue?

For modulus $m$ the complete image follows by evaluating each polynomial on the finite forward orbit of $1$ under doubling modulo $m$, including the transient. This computes residues of *integer* gain-two flips. It also retains the common exponent in both terms of the polynomial.

The least modulus that excludes $E_{61}$ is 252. As $252=4\cdot9\cdot7$, the first failure is already visible as a three-way compatibility problem. Each pair of prime powers admits a physical witness.

| Modulus | Target residue | Smallest matching midpoint |
| ---: | ---: | ---: |
| 28 | 8 | 92 |
| 36 | 28 | 28 |
| 63 | 1 | 190 |
| 252 | 64 | none |

For $p\ge3$, the Euclid number modulo 252 has period six as a function of $p$. The powers of two vanish modulo 4 and have period six modulo 63. All $p\equiv1\pmod6$ in this range give 64. For $1440=32\cdot45$ the period is twelve once $p\ge6$. The residues of $p\bmod12$ excluded by this wheel are precisely $1,3,4,5,7,8,9,11$. This contains every prime exponent at least seven, whether or not its Mersenne number is prime.

Even paying for the mod-3 condition alone changes the optimal flip. The absolute closest midpoint to $E_{61}$ had signed error $-2^{59}$. The closest midpoint congruent to $E_{61}\pmod3$ has signed error **$+11\cdot2^{59}+2$**, realized at widths $(60,59)$ with five-vertex core mask 29, $r=0,s=1$ and reversal of ordinary bit 8. Every nonconstant ray is strictly increasing because $A\ge0$ and $3A+B>0$. Searching one full dyadic residue orbit beyond each ray's crossing of the target therefore certifies the phase-constrained nearest value. [Absolute optimum at exponent 61](../seven_path_fifteen_choices_20261130/PORTS.md)

There is a boundary to the uniform statement over exponents. For **every** finite modulus $m=2^s h$ with $h$ odd, there are arbitrarily large integer exponents $p$ with $E_p\bmod m\in S\bmod m$. Take $p\equiv2\pmod{\operatorname{ord}_h(2)}$ and $v\equiv0$ for the same period, with $p-1,v\ge s$ and $v\ge1$. Use period one when $h=1$. Then $E_p\equiv 6\equiv 6\cdot2^v\pmod h$, and the two numbers agree modulo $2^s$. The plane $6V$ provides an actual gain-two witness. Restricting to prime exponents removes this escape at modulus 1440.

## The target language needs one unbounded counter

To count the spectrum, group genuinely mixed quadratic rays ($AB\ne0$) under dyadic changes $t\mapsto2^j t$. Two such rays with infinitely many common values have bounded difference of their exponents because their quadratic leading terms are comparable. On a subsequence the difference is constant, and equality at infinitely many arguments identifies the two polynomials after this shift. A mixed quadratic and a single-power ray could coincide infinitely often only if a similar comparison fixed the difference of the single exponent and twice the quadratic exponent. The linear term would then have to vanish. These arguments also show that different normalized groups have finite intersection.

There are 28 normalized mixed groups. Each contributes $\frac12\log_2 X+O(1)$. For the remaining rays, group $n2^j+C$ by the odd part of $n$ and the constant. An affine ray supports both eventual parities of $j$, and a pure quadratic supports one. Counting the occupied parity classes gives 65, each again contributing $\frac12\log_2 X+O(1)$. This proves the coefficient $93/2$.

The ordinary binary expansions of $S$ form a **context-free, nonregular language**. For each mixed quadratic, expand $At^2+Bt+C$ in base $t=2^k$. For large $k$, each of its two lower digits is a fixed constant or $t$ minus a fixed positive constant, after carrying or borrowing. In binary each padded digit is consequently a fixed suffix preceded by zeros or ones to length $k$. The leading digit is fixed. A pushdown automaton can guess the fixed boundaries and compare the two run lengths up to their fixed offset with a stack using one counter symbol. Finitely many small exceptions and a finite union preserve this description. Affine rays require only one padded block.

For nonregularity, the physical ray $32\cdot4^k+6\cdot2^k$ has binary words $1\,0^{k+2}\,11\,0^{k+1}$. If a finite automaton recognized $S$, then on every sufficiently long first zero run it would repeat a state. One may insert any multiple of $D=\operatorname{lcm}(1,\ldots,s)$ extra zeros there, where $s$ is the state count. The final zero run still identifies $k$. Taking $k\le N/4$ and at most $N/4$ extra zeros gives $\Omega(N^2)$ distinct accepted words of length at most $N$. The counting theorem gives only $O(N)$. Thus finite residue automata can decide individual local tests, while exact recognition needs unbounded memory.

## What transfers to the larger search

- The Berggren/divisor construction transfers an entire prime-power factor between two arms and keeps a product fixed. Here the same factorization yields actual width candidates and exposes the zero-product rays. Its physical side condition is exact dyadic width. [Berggren divisor lift](../chanpak_berggren_divisor_twins_20261123/SQUARE-GAP-LIFT.md)
- The single-address Fibonacci construction allows arbitrary positive binary words and realizes all compatible congruences for a literal gain-two flip. Its pair $7,9$ passes every modulus despite the forbidden endpoint. In these two transitive blocks, the same residue-orbit test first rejects the target at 252. This distinguishes the arithmetic freedom supplied by the word from the freedom supplied by two block sizes. [Fibonacci profinite tape](../chanpak_profinite_automata_20261122/PROFINITE-TAPE.md)
- Farey flanks keep the sum of two addresses fixed while changing the phase and preserve a cube-root error bound. An enlarged receiver grammar can be tested by asking whether it supplies an actual midpoint congruent to 64 modulo 252, then whether its allowed words decouple the two zero runs with a controlled integer error. Passing the wheel alone cannot establish an exact flip. [Phase-constrained Farey bracketing](../chanpak_decimal_kernel_20261122/CUBE-ROOT-PHASE.md) · [Collatz parity-cylinder comparison](../chanpak_farey_two_three_clocks_20261122/COLLATZ-MAHLER.md)

Run from this directory. In the bit encoding for ordinary arcs, pairs are lexicographic from the least significant bit, and one marks a backward orientation.

~~~sh
c++ -O3 -std=c++17 ../seven_path_fifteen_choices_20261130/ports.cpp -o /tmp/arith-ports
python3 -B ARITH-phase.py /tmp/arith-ports --exponent 61
python3 -B ARITH-phase.py /tmp/arith-ports --midpoint 2098688
python3 -B ARITH-phase.py /tmp/arith-ports --flanks 91 628 5 64
awk '/^int main\(/ {exit} {print}' ../seven_path_fifteen_choices_20261130/ports.cpp > /tmp/arith-port-prefix.hpp
c++ -O3 -std=c++17 -include /tmp/arith-port-prefix.hpp ARITH-seven.cpp -o /tmp/arith-seven
/tmp/arith-seven > /tmp/arith-seven.data
python3 -B ARITH-seven.py /tmp/arith-ports /tmp/arith-seven.data
~~~
