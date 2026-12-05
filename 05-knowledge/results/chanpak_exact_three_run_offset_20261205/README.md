# The 23 anchor with two growing gaps and a growing middle

There is an exact three-parameter family of tournament forks
\[
23+4m\longrightarrow 23+6m,\qquad 23+4m\longrightarrow25+6m
\]
with \(k,\ell\ge1\) independently growing zero runs and \(t\ge9\) an independently growing inner one run. This closes the constant defect of the [three-run comparison-word family](https://github.com/eliottcassidy2000/math/blob/b6ee5078ad1cb3e676a2cffa7886e1209de95cfe/05-knowledge/results/chanpak_two_independent_gaps_and_signed_burst_20261205/README.md). It does not cover arbitrary prescribed \(m\).

## The three quantities a suffix exposes

Write \(H\) for the Hamiltonian path count, and take \(H(\varnothing)=1\). Let \(A\) be an ordered transitive prefix ending in comparison bit 0, with bit 1 meaning that the apex beats the vertex. Append a core \(S\), with every arc \(A\to S\), sharing the apex \(v\). Set \(a=H(S)\), \(h=H(S+v)\), and
\[
B=\sum_{\varnothing\ne U\subseteq S} H_{\to v}(U)\,H(S\setminus U),
\]
where the first factor counts paths in \(U\) whose last vertex beats \(v\). Then
\[
H(A,S,v)=a\,[H(A+v)-1]+B\,\operatorname{val}(A)+h .
\]
Partition paths by the locations of the vertices of \(A,S\) before and after \(v\). When no \(S\) precedes \(v\), the paths of \(A+v\) with some \(A\) after \(v\) contribute \(a[H(A+v)-1]\). When both some \(S\) precedes \(v\) and some \(A\) follows \(v\), the latter may be any nonempty subset of sites whose bit is 1; since the final bit is 0, precisely \(\operatorname{val}(A)\) choices work. The remaining paths have all of \(A\) before \(v\) and contribute \(h\). Thus matching \((a,B)\) freezes both growth channels, and \(h\) is an offset-only edit.

A literal **3→5**: the four-site core \(C_3\to\{3\}\) with word 0001 and the core \(\{0\}\to C_3\) with word 0011 both have \((a,B)=(3,9)\), with \(h=3,5\). There is also a pure +26 switch on seven sites: use word 0111110 and put \(C_3\) at positions 1–3 or 0–2 (zero-based), respectively, leaving all other sites ordered singleton blocks. The shared profile is \((3,99)\) and the two counts are 51,77. These local moves prove independent offset control; neither is pasted onto the old boards unchanged.

## Exact construction

Each row denotes the word \(P0^k\,U_{\rm head}1^{t-8}U_{\rm tail}0^\ell W\). Forward arcs run from earlier to later sites, except for the single backward arc indicated in \(W\) (zero-based positions). The apex comparisons follow the bits. All rows have the same roster.

| row | P | head | tail | W | reversed pair in W |
|---|---|---|---|---|---|
| center | 010001100110100010010111 | 01101000 | 10010111 | 01001110 | 3,5 |
| lower | 100000101100001000111101 | 11000010 | 00111101 | 10000011 | 5,7 |
| upper | 011111101011110001000011 | 10111100 | 01000011 | 11111001 | 5,7 |

The suffix values \((a,B,h)\) are \((3,231,83),(3,186,101),(3,192,193)\). They can be computed by subset path DP: initialize each singleton at its only endpoint; extend each state \((J,u)\) along \(u\to w\) to \((J\cup\{w\},w)\); sum over the endpoints. Count \(B\) using the same table without the apex in \(J\). The search took \(z\) from common multiples of \((35,65,63)\), and used chain suffixes with one directed-triangle block instead of two binary radix places. In \(B/a\) a singleton is a radix-2 digit (0 or 1), a triangle is a radix-4 digit (the number of its vertices beating the apex), and earliest comes least significant. For the triangle, all subset/complement pairs have total weight 12, four times the whole-triangle path count 3; the weighted contribution ending at a given triangle vertex is 3. This gives the radix rule, and made it possible to search the suffix independently of the growing runs.

In the displayed rows let \(X=2^k,Y=2^\ell,M=2^t-1,L=t+8\), and let \(z\) be the value of \(P\). Write \(u=\operatorname{val}(U)\), \(r=\operatorname{rev}_L(U)\), \(d=1+B/a\). Put \(F(q)=H(\mathrm{bin}(q))-q+(q\bmod2)\) for the transitive chain-apex word. Its recurrence starts at \(H=1,z'=0\), adds \(z'+(z'\bmod2)\) to \(H\) when appending 0, and always updates \(z'\gets2z'+b\). Scanning the prefix and substituting the suffix identity gives
\[
H= a(zd2^LXY-zrX+udY+F(z)+F(u)-2)+h.
\]
Here \(z=131837(35,65,63)\), \(d=(78,63,65)\), \(u=M(105,195,189)\), \(r=M(234,189,195)\). The three growing coefficients in \(X,Y\) are proportional in the exact ratio 4:6:6, including as \(t\) varies. The \(F(z)\) values are \((-4201301,-6301947,-6301977)\); writing \(Z=2^{t-8}\), \(F(u)\) is \(-24570Z+195\) for the center and \(-36855Z+291\) for both targets. These identities follow by the same recurrence: the internal ones leave \(H\) unchanged and make the running \(z'\) affine in \(Z\), then the fixed tail preserves affinity.

In \(2H_- -3H_0\), all varying terms cancel; the prefix and middle contribute \(3\cdot8=24\), and the suffix gives \(2\cdot101-3\cdot83=-47\). In \(H_+-H_-\), the prefix contributes \(3(-30)\), and the suffix gives \(193-101=92\). Thus
\[
2H_- -3H_0=-23,\qquad H_+-H_-=2.
\]
The oddness of tournament path counts gives \(H_0\equiv23\bmod4\), so \(m=(H_0-23)/4\) is integral. At \((k,\ell,t)=(1,1,9)\), the counts are
\[
562786876386539\ \longrightarrow\ 844180314579797,\ 844180314579799.
\]

## Actual arc routes and the two tests

The endpoints differ by 26 and 27 arc reversals respectively: 24 or 25 comparisons, plus two core arcs. The upper route has a stronger certificate: it never falls below the center or exceeds the upper target. Number the 48 fixed comparison positions left-to-right, skipping the three growing runs; use 48 for the core reversal at W pair (3,5), and 49 for (5,7). Flip in this order:
\[
17,19,29,21,24,45,43,27,32,35,33,13,16,37,11,8,9,4,49,48,25,46,47,3,42,40,2 .
\]
For each intermediate row, use the suffix identity with its current (possibly two-reversal) suffix. Its count is multi-affine in \((X,Y,Z)\): a fixed zero or one run acts affinely in its own power of two by the transitive scan. Evaluate at the eight combinations \(X,Y,Z\in\{2,4\}\), and take Boolean finite differences to obtain coefficients in \(X/2-1,Y/2-1,Z/2-1\). Each coefficient lies between its center and upper endpoint values, certifying the band for all permitted \(k,\ell,t\). No cap is asserted for the lower route, and the upper route is not asserted step-by-step monotone.

The two Collatz axes have an exact counterpart here: legal tournament edits and the numerical constraint on the counts are separate. More specifically, the two interface counts are frozen and a third count can go from 3 to 5 with no change to the transmission of either variable. The suffix triple is not a general stopping rule or an assertion that every absolute height occurs.
