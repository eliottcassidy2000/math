# An exponentiation triangle and primes acquired by the puncture clock

Continues the [four-vertex boundary atlas](FOUR-VERTEX-BOUNDARY-QUATERNION-ATLAS.md), [three-puncture twin rail](TWIN-RAIL-PROJECTIVE-THREE-CARRY.md), [summand/multiplicand Farey basis](../../../07-reflections/summand-multiplicand-farey-basis-merge-codex-s171.md), [AMM 12592 and the Collatz carry guard](../amm12592_collatz_carry_guard_20261130/README.md), and [the 15–16–17 then 23 square-sum microcosm](../microcosm_squaresum32_metagraph_selector_20261116/SQUARESUM32.md). The rail's new prime hits below are obstructions to iterated avoidance; they are not new twin primes.

## 1. Two legs that really are sum and product

Expand one Gaussian product:
\[
(a+i)(b+i)=(ab-1)+i(a+b),\qquad
(ab-1)^2+(a+b)^2=(1+a^2)(1+b^2).
\]
The shifted multiplicand \(ab-1\) and the summand \(a+b\) are the two coordinates. The shift arises from \(i^2=-1\); with the split unit \(j^2=1\) the corresponding norm is indefinite, not Pythagorean. Once the composition law is fixed, exponentiation is repetition in that law: \((a+i)^k=X_k+iY_k\) has the exact hypotenuse \((1+a^2)^{k/2}\), and the normalized direction has its angle multiplied by \(k\). For \(a=2,k=2\), the two legs are 3 and 4 and the hypotenuse 5. This is an exact version of exponentiation as hypotenuse on the repeated-input family, not an assertion about ordinary \(a^b\) for arbitrary independent operands. The same composition takes \((a,b)\) to \((ab-1,a+b)\); complex conjugation preserves the hypotenuse and reverses exactly the second leg.

The unit-complex quotient \(z=u+u^{-1}\) forgets the sign of the angle but not the next doubling: \(u\mapsto u^2\) becomes \(z\mapsto z^2-2\). This is the parameter \(-2\) quadratic Mandelbrot map; its critical orbit \(0,-2,2,2,\ldots\) stays bounded. This links our earlier angle-doubling chart to a genuine quadratic at a particular parameter, not to a parameter-space conjugacy.

## 2. Transport the three punctures, then change the operation

The Möbius map \(z=2t/(2-t)\) sends \(0,1,\infty\) to \(0,2,-2\); divide by 2 to see \(0,1,-1\). The same \(-2\) quadratic, pulled back to the cross-ratio chart, is
\[
\mathcal D(t)=1+\frac4t-\frac4{t^2},\qquad
0\longmapsto\infty\longmapsto1\longmapsto1 .
\]
Unlike the earlier order-three rotation, this is a noninvertible coalescence. The relabeling of punctures alone does not specify the dynamics.

For an odd prime \(p\), every finite \(z\) is \(u+u^{-1}\) with \(u\) in the split \(C_{p-1}\) or in the norm-one \(C_{p+1}\) in \(\mathbb F_{p^2}^\times\). This follows because the roots of \(U^2-zU+1\) are either rational over \(\mathbb F_p\) or exchanged by Frobenius. The only trace ambiguities are \(u\leftrightarrow u^{-1}\); the two tori overlap at \(u=\pm1\). The punctures correspond to order dividing four. Consequently a trace of order \(2^m\) first hits the punctures after \(\max(m-2,0)\) steps; an odd part of the order greater than one survives forever. See [Gassert on Chebyshev graphs](https://arxiv.org/abs/1209.4396) for the general finite-field framework.

Write \(a=v_2(p-1), b=v_2(p+1)\). Exactly \((2^a+2^b)/2\) finite traces are eventually lost; add the projective infinity \(z=\infty\) (the nonsingular fourth setting \(t=2\)), which is fixed and survives. For each \(k\ge1\), exactly \(2^k\) new traces first hit at step \(k\) if \(p\equiv \pm1\bmod 2^{k+2}\), and zero otherwise. Indeed precisely one torus can contain order \(2^{k+2}\), and the \(\varphi(2^{k+2})\) primitive phases are paired by inversion. In particular only primes \(p\equiv\pm1\bmod8\) add first-step obstructions. At \(p=13\) there are just the three original punctures, whereas \(p=23\) has two extras from the nonsplit torus of size \(24=2\cdot12\). In the four-vertex language, three punctures plus one new projective fixed setting is a literal 3+1, but no intrinsic tournament orientation identifies it with the 3+1 split of analytic inputs.

## 3. A new prime at every step, and infinitely many on the nonsplit side

Start on any positive 6-rail center \(x=6n\). In the new chart
\[
z_0=\frac{2(x-1)}{x+3},\qquad z_k=A_k/B_k,\quad
(A_{k+1},B_{k+1})=(A_k^2-2B_k^2,\ B_k^2).
\]
The starting fraction is reduced (the gcd divides 8 and \(x+3\) is odd); coprimality stays exact. Also \(B_k\) is odd and divisible by 3, and \(v_2(A_k)=1\), \(A_k\equiv1\bmod3\) at all levels. Let \(r_k=A_k/2\). Then \(r_0=x-1>1\), and for \(k\ge1\)
\[
r_k=2r_{k-1}^2-B_0^{2^k}\equiv1\bmod 2^{k+2}.
\]
For \(k=1\), use odd squares modulo 8. For the induction, squaring \(r_{k-1}\equiv1\bmod2^{k+1}\) and the identity \(B_0^{2^k}\equiv1\bmod2^{k+2}\) (odd-square induction) give the displayed result. The mod-3 condition excludes \(r_k=1\); the mod-8 condition excludes \(r_k=-1\). Thus every \(|r_k|\) has a prime factor \(p\ge5\).

Such a prime yields \(z_k=0\bmod p\), with all denominators invertible. Its earlier trace cannot already hit a puncture (after the hit 0 the trace goes \(-2,2,2,\ldots\); after either other hit it never returns to 0). Thus any \(p\mid r_k\) has exact original phase order \(2^{k+2}\) and
\[
p\equiv1\pmod{2^{k+2}}\ \text{(split)},\qquad\text{or}\qquad
p\equiv-1\pmod{2^{k+2}}\ \text{(nonsplit)},
\]
and the sets of odd prime divisors of the \(r_k\) are pairwise disjoint. If \(r_k<0\) for \(k\ge1\), the positive magnitude is \(-1\bmod 2^{k+2}\), so an odd total multiplicity of its prime factors is nonsplit. There are infinitely many negative \(r_k\). Otherwise \(z_k\in(0,2)\) eventually, and \(d_k=2-z_k>0\) grows by \(d_{k+1}=d_k(4-d_k)>2d_k\) as long as the run stays positive. This is impossible. All traces are strictly between \(-2\) and 2: they start there, stay in the closed interval, and their reduced denominators never drop to 1. For \(n=1\) the first odd parts are \(5,-31,-4639,-6079\).

This shows something the projective rotation could not do: acquire genuinely new, increasingly deep prime obstructions. It also shows why acquiring primes and producing prime sandwiches are opposite demands here. The moves act on rational charts and the height inequality for the least positive 6-rail lift is still missing.

## 4. The exact 12–13–23 transports

In \(\mathrm{PG}(2,3)\), remove one point from the thirteen. Its pencil of four lines splits the other twelve into four disjoint triples. The line action is \(\mathrm{PGL}_2(3)\cong S_4\), acting on the same four-element projective line as the previous boundary template. The kernel of this action in the projective point stabilizer has order 18: coordinates fixing \([1:0:0]\) have block matrices \(\bigl(\begin{smallmatrix}1&v\\0&A\end{smallmatrix}\bigr)\) and those acting trivially on directions have \(A=\pm I\). The quotient can again act on the three perfect matchings with Klein kernel. This is a genuine four-board over a 12-counter system, without identifying a point stabilizer with the entire \(M_{12}\). In the [Conway–Elkies–Martin 13-point puzzle](https://arxiv.org/abs/math/0508630) it is allowing legal hole moves and returning the hole that gives the larger Mathieu group on the twelve counters.

A different mark takes the 24 Golay coordinates to 23, yielding \(M_{23}\) as the point stabilizer of \(M_{24}\). An **ordered** dodecad and its complement give \(12+12\) with setwise dodecad stabilizer \(M_{12}\); forgetting which dodecad is first gives \(M_{12}:2\). Keep both markings and the layout is \(11+1+12\) before deleting the marked point; the group fixing that point and its containing dodecad is the degree-12 point stabilizer \(M_{11}\). These are actual stabilizers from the [ATLAS \(M_{24}\) action](https://brauer.maths.qmul.ac.uk/Atlas/spor/M24/), rather than an assertion that \(M_{13}\) is a sporadic simple group or that \(M_{12}\) embeds in \(M_{23}\). The calendar of what to forget matters: a marked point in the projective plane removes one point and leaves four fibers of size three; marking one of two dodecads and a point removes the same numerical unit but retains a split dodecad. In the Chebyshev calculation 12 also occurs as \(13-1\) and as \((23+1)/2\); these are separate split/nonsplit torus sizes, not group identifications.

## 5. The 3+1 split in the probability chart

One-scale forms \(0/0,\infty/\infty,0\cdot\infty\) have a projective ratio after taking local coordinates; \(\infty-\infty\) has an extra chart exactly after leading cancellation. This is a **scale** split. The small square-sum graphs at \(15,16,17\) followed by \(23\) are instead a **height** split, and the tetrahedron's three ordinary charts and one extra finite chart are a **sign** split. They share a useful question, “what did the three parallel tests forget?”, not a literal identification.

For an exact transitive/intransitive probability model, on a triangle mix uniformly over the two cyclic orientations with probability \(t\), and uniformly over the six transitive ones with probability \(1-t\). Let \(X,Y,Z\in\{\pm1\}\) read the cyclically ordered arcs. Every first marginal is fair for every \(t\). But
\[
I_{\rm cyclic}=(1+XY+YZ+ZX)/4,\qquad \mathbb E[XY]=(4t-1)/3.
\]
Hence the second moment sees exactly the information that the first moments forget. On four vertices the marked count of cyclic faces \(K\) is \(0,1,2\) respectively at the transitive, triangle-plus-apex, and strong nodes, and \(H=1+2K\).

For a direct Bernstein-budget reading on the four-vertex Hamilton spine, independently reverse each of the three free chords with probability \(r\). The zero-reversal board has one path; the one-reversal layer has counts \(3,5,3\) for the short, long, short chords; all two- and three-reversal boards have five. Consequently \(\mathbb E H=5-4(1-r)^2\). At \(r=1/2\) this gives 4; at finite-field \(p=7\) it is a different sampling rule, giving \(19/5\) by the preceding atlas. A deterministic pairing that is fair for every unknown \(r\) is certified by equal counts in each Hamming-weight layer (the Bernstein terms are linearly independent), precisely the bias-free principle from the repository's **AMM 12592** work. I did not identify a probability statement numbered 12952, so no theorem is attributed to that number.
