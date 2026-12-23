# Signed dyadic offsets give complete trees of ordinary heights

**PROVED with a finite profile certificate.** For every $e\ge5$ all 10,593 consecutive odd integers
$$
          61425\cdot 2^e-21185,\ldots,61425\cdot 2^e-3,61425\cdot 2^e-1
$$
are Hamilton path counts of strong tournaments. For every $e\ge6$ all 1,875 odd integers immediately below $4455\cdot2^e$ occur together with their septuples. Orders are $e+O(1)$. No primality condition is needed.

Label the two children of $H$ by $2H-1,2H+1$. From $61425\cdot2^e-1$ every node through depth **13** occurs. From $4455\cdot2^e-1$ every node through depth **10** occurs together with its septuple. These are trees of ordinary count values. A different core may be chosen at each node. There is no assertion of a single tournament extension realizing both children.

## The signed constant from a doubled prefix

Use [the four marked integers](chan-pak-remarking-23-and-seven.md#the-four-integers-to-keep). In an ordinary tournament $C$, a tag marks a vertex beaten by apex $b$. Let $h=H(C)$, $k=H(C+b)$ and let $t$ count ordered splits into two directed paths with the first ending at an untagged vertex, the second possibly empty. Set $A=h+t$. Add an unpadded positive even binary word $x$ before $C$, with all cross arcs forward, letters recording wins by $b$. The ordinary count is
$$
             k+Ax-hP(x),\qquad
 P(0)=0,\quad P(2q+j)=P(q)+j(q+(q\bmod2))\quad(j=0,1).
$$
The endpoint term disappears because $x$ is even. If $A=2^v a$ with $a$ odd, take $x=u2^{e-v}$ for any odd $u\ge1$ and $e>v$. Doubling fixes $P$, hence the result is
$$
                   au\,2^e+\underbrace{k-hP(u)}_{\text{signed offset}} .              \tag{1}
$$
For a requested odd slope $m$ one may try every divisor $a\mid m$, setting $u=m/a$. At $u=1$ a positive intercept is compulsory. The negative offset uses the nonlinear carry itself. Every accepted profile has an untagged vertex reachable from all vertices of $C$. Thus the new tournament is strong since $b$ beats the first site.

For a target $T=m2^e+d$ in a certified range, test $au=m$, $k-hP(u)=d$. This forces the ordinary height exactly. To realize $7^jT$, test $7^jm,7^jd$ separately. There is no quotient to bound inside the ranges.

## Exact coverage

For each row, every integer $e$ at least the last entry works. Use all offsets $d$ with $d$ odd, of the sign shown, and $|d|\le2r-1$ for the indicated width $r$. Every $7^j(m2^e+d)$ up to and including the listed multiplier is attained.

| $m$ | signed width | largest multiplier | certified $e$ threshold |
|---:|---:|---:|---:|
|61425|-10593|1|5|
|10605|+4091|1|4|
|4455|-1875|7|6|
|855|+690|7|5|
|165|-1214|7|11|
|165|+500|7|7|
|135|-329|49|10|
|135|+111|49|5|
|135|-47|343|7|
|3|-18|49|13|
|3|+35|49|11|
|3|-1|16807|5|
|3|+2|2401|7|
|9|-300|7|14|
|9|+540|7|12|
|9|+2326|1|14|
|27|-304|7|13|
|27|+444|7|10|
|27|-36|343|11|
|27|+15|343|6|
|975|-317|49|8|

For the tree claim, at depth $i$ the offsets from $m2^{e+i}$ are precisely all numbers of the chosen sign with odd magnitude from 1 to $2^{i+1}-1$, by the child rule. Thus a row of width $r$ covers **all** levels $i$ with $2^i\le r$. For example $135\cdot2^e-1$ gives depth eight through multiplier 49 and depth five through multiplier 343 when $e\ge10$.

## Eight readings at every positive binary address

A related construction permits an arbitrary positive integer $y$. Put
$$
                    p=139+696y-45P(y).
$$
All six $p-2j$ for $0\le j\le5$ and both $7p$ and $7(p-4)$ occur. In the table use $x=4y$ for the first six, $x=2y$ for the last two. Arc strings are upper triangles in lexicographic pair order with 1 pointing forward. Bit zero of each tag mask refers to vertex zero.

| $k$ | $h$ | $A$ | tags | arcs |
|---:|---:|---:|---:|---|
|129|45|174|30|110101101110111|
|131|45|174|29|110011110110111|
|133|45|174|237|1110111111111111111111101110|
|135|45|174|23|110101101110111|
|137|45|174|30|110011110110111|
|139|45|174|23|110011110110111|
|945|315|2436|488|111001111111111111111111111011100101|
|973|315|2436|492|111111111100111111011111101001111111|

The same table retains four independent letters when the binary prefix is replaced by an arbitrary marked left tournament $X$, including a chain with one more apex. Use $X00$ before the first six cores and $X0$ before the last two, each zero an untagged singleton appended in order. Write $h_X=H(X)$, $k_X=H(X+b)$, $c_X$ for the split count starting the second path at a tag, and $e_X$ for the number of full paths ending at a tag. Appending zero preserves $h_X$, doubles $c_X$, sets $e_X$ to zero and adds $c_X+e_X$ to $k_X$ by the ordered join formula. Hence with
$$
 p=45(k_X-h_X)+651c_X+45e_X+139h_X
$$
the eight readings become $p-2jh_X$, $7p$, $7(p-4h_X)$. The multiplier persists while the additive unit in this construction still needs $h_X=1$.

## Finite certificate and scope

Run the [checker](../04-computation/experiments/chan_pak_signed_dyadic_trees.cpp) with nauty's tournament generator. It uses only the positive witnesses found. Exhaustiveness of the generator is unnecessary.

    c++ -O3 -std=c++17 04-computation/experiments/chan_pak_signed_dyadic_trees.cpp -o /tmp/cp-trees
    (for n in 3 4 5 6 7 8 9; do gentourng -q "$n"; done) | /tmp/cp-trees 4455 -3749

The optional arguments print a witness for one requested slope and offset. The checker computes counts of paths on each subset by first and last vertex. For each nonempty proper subset and its complement it multiplies the corresponding end and start counts to accumulate $C_{ij}$, the number of splits ending at $i$ and starting at $j$. If $W$ is the tag set and $E_i,S_i$ are full ending and starting counts, then
$$
 t=\sum_{i\notin W}(E_i+\sum_j C_{ij}),\qquad
 k=\sum_{i\notin W}E_i+\sum_{j\in W}S_j+\sum_{i\notin W,j\in W}C_{ij}.
$$
The code updates these sums one tag at a time and checks reachability before accepting a witness. For each required point the stored shift $v$ must be below the listed threshold. The eight separate profiles are also checked.

**OPEN.** Finite dyadic bands recur at every higher exponent but have fixed absolute widths. Their union through height $X$ has only $O(\log X)$ values. The eight-address construction has an unrestricted input but a fixed coefficient of $P$. Neither supplies the missing arbitrary prescribed integer in Chan–Pak.
