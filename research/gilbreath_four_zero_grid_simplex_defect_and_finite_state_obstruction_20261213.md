# The four-zero grid, simplex defects, and what a finite-state Gilbreath rule loses

This note uses the [March staircase trinity](https://github.com/eliottcassidy2000/math/blob/2476ce4fbe27a5d5ff644c860ba11a48734f881d/07-reflections/the-polygon-simplex-staircase-trinity.md), the [July two-axis figurate audit](https://github.com/eliottcassidy2000/math/blob/b8e0b9bb9b0470a5ba1da1eccb89cf1f1d532726/04-computation/figurate_two_axes_macmini_S109.py), the [September Pascal/Fermat sea experiments](https://github.com/eliottcassidy2000/math/blob/7abf395692b24a8fda0b9c4d099982bb894d3d91/04-computation/experiments/gilbreath_fermat_tower_20260926.py), and the December [marked sphere](https://github.com/eliottcassidy2000/math/blob/8b64c968f423a3b237d78dce1e41edd9beb2ae1f/05-knowledge/results/riemann_sphere_triangle_signature_20261208/README.md) and [curried seams](https://github.com/eliottcassidy2000/math/blob/0642c3488ef56d4abc26ffa159b7d0bffb0b5de9/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md). The shared operations below are literal where specified; they do not equate the prime gaps with a polynomial lattice.

## 1. Two diagonals, one half-step, and the gap-one triangles

For cells $(x,y)\in\mathbb Z^2$ use the marked diagonals
```
u = x+y,    q = x−y+1,    v = q/2,
F(x,y) = u v = T_x−T_(y−1),   T_n = n(n+1)/2.
```
The inverse is $x=(u+q-1)/2,\ y=(u-q+1)/2$, so the exact range uses opposite-parity integers $(u,q)$. When $q$ is even the second axis is integral and $u$ odd; when $q$ is odd the second axis is a strict half-integer and $u$ even. Those are the two typed lanes that make the product integral; all half-integers are not a ring. The central square at $x=-1,0$ and $y=0,1$ has the four marked products $(-1)\cdot0$, $0\cdot(1/2)$, $0\cdot(-1/2)$ and $1\cdot0$. There are additional zeros along its two extended diagonal axes. The adjacent horizontal rows $y=0,1$ both read $T_x$; the vertical columns $x=-1,0$ read $-T_{y-1}$. This accounts for the sign as well as the duplication.

Squaring the Gaussian integer $u+iq$ gives signed legs $A=u^2-q^2$ and $B=2uq=4F$, with hypotenuse $C=u^2+q^2$. The opposite-parity coprime wedge $u>q>0$ parametrizes every primitive Pythagorean triangle once with the even leg marked. Horizontal rows fix $C-B=(2y-1)^2$; vertical columns fix $C+B=(2x+1)^2$ with signed $B$. In the two central horizontal rows the normed gap is exactly one. This yields the gap-one family $(2n+1,4T_n,4T_n+1)$ for $n\ge1$. Reflection $y\mapsto1-y$ interchanges $u,q$, preserving the even leg and hypotenuse and reversing the odd leg's sign.

A typed currying is to fix the slope $t=q/u$ first. The sphere coordinate is the Möbius map $(1+it)/(1-it)$, equal on real slopes to $(A+iB)/C$; a second input $C$ restores the marked metric triangle. The projective coordinate forgets scale: $(2,1)$ and $(6,3)$ have the same slope and respective products $1,9$. Even an east grid step does not descend to slope alone: the two examples become $(3,2)$ and $(7,4)$. The cell product itself has the two indeterminacies $(0,\infty)$ and $(\infty,0)$ on the product of projective lines. Near the first, use $w=1/q$; the exceptional direction $[u:w]$ in the point blow-up determines the missing value $[u:2w]$. Dropping that mark makes the two iterated limits disagree. None of these projective identifications preserves literal absolute differences. In fact each horizontal grid row has successive absolute-difference rows $|x+1|$, then $1$, then $0$, irrespective of $y$.

## 2. One zero, two figurate operations, one exact change of regime

On the half-line with zero boundary let $J$ be inclusive partial summation and let $\delta_s$ be the *deficit* of inserting a zero at site $s$ in a column of ones. Then
```
J^r δ_s(n) = [n>=s] binom(n−s+r−1,r−1),  r>=1.
```
Thus the marked deficit, not the entire edited column, runs through simplex dimensions as $r$ increases. Its generating function is $z^s/(1-z)^r$: the pole order tracks dimension and the numerator tracks the missing site. The polygonal shape axis instead stays in degree two:
```
P_m(n) = T_n+(m−3)T_(n−1).
```
It alters the weights of two shifted triangular seeds rather than increasing the summation depth.

Write $D f(n)=|f(n)-f(n-1)|$ (reflect for the left-edge indexing of the prime picture). For positive integral amplitude $h$ and $0\le j\le r$,
```
D^j(h J^r δ_s) = h J^(r−j) δ_s.
```
Before the impulse is reached, the partial-sum rows are nondecreasing, so the absolute value does not alter their backward differences. After those $r$ steps, the state is supported on the two-value alphabet $\{0,h\}$. Now $D$ is XOR after dividing by $h$, so the continuation is the Pascal/submask cone. Complementing the impulse in a constant all-$h$ row produces exactly the same absolute-difference evolution from time one onward. More generally reduction modulo two turns the integer truncated derivative into the additive rule exactly; higher moduli cannot merely forget the sign.

In the supplied prime diagram, the consecutive raw gaps $2,2$ at $3,5,7$ create the marked zero on the next row. The idealized raw row $(1,2,2,4,2,4,\ldots)$ produces $(1,0,2,2,\ldots)$, then reaches the fixed $(1,2,0,0,\ldots)$. An odd anchor $1$ stays $1$ against any two-valued $\{0,2\}$ flank. The actual alternating raw prefix stops at the gap $23\to29$, not the expected gap two; beyond a certified cap the binary deduction cannot be continued just from this diagram.

### Binary anchor and a Rule 30 control

For an even amplitude $h\ge2$, start a forward absolute-difference row with anchor $1$ and an all-$h$ tail except for a zero at tail index $s$, numbered from zero. The tail remains binary after dividing by $h$. An adjacent tail value zero leaves the anchor unchanged; the value $h$ exchanges $1$ and $h-1$. Summing the successive boundary bits of the tail gives the toggle parity
```
[ t >= 1 ] XOR (binom(t,s+1) mod 2).
```
The first term is the one step in which the uniform background survives; the second follows from $\sum_{j<t}\binom js=\binom t{s+1}$. The anchor is pinned when $h=2$ but visibly responds when $h\ge4$. Thus the same Pascal geometry and a different amplitude give different lifted boundary verdicts. Each binary digit of (time,offset) permits exactly three pairs $(0,0),(1,0),(1,1)$ for the impulse to survive, so a depth-$<2^k$ impulse cone has exactly $3^k$ marked sites. This is a genuine ternary motif produced by *binary* arithmetic, not a mod-three cellular factor.

Ordinary Rule 90 permits XOR superposition. Rule 30's local map $a\oplus(b\lor c)$ already fails it in the first row: $(0,1,1)$ outputs one, whereas XOR of the outputs of the separate unit defects $(0,1,0)$ and $(0,0,1)$ is zero. So overlapping Rule 30 sources need a retained joint state, not the same binomial response. On a variable-length binary work tape, by contrast, a machine can preserve each arbitrarily large cell value, compare neighboring integers, subtract, and write the next row; the finite-radius impossibility above does not apply to that encoding or to its work time.

Local peer cross-checks sharpen the distinctions: the [two-scan medial defect](https://github.com/eliottcassidy2000/abstract-structures/commit/d8c290f98c47bffd84e06b1daae6dbb08d4ec628) prices one noncommuting square, the [curried unknown-horizon reader](https://github.com/eliottcassidy2000/math/commit/fc9d398fc3355d1f7844c5ad36219fa55f32d602) concerns binary memory, and the [sparse rescaling simulation](https://github.com/eliottcassidy2000/abstract-structures/commit/d370f472d1e3d53477ce75fa5ca058228a1a7803) inserts zeros between sites at power-of-two spacings. Those are different from the fixed-radius finite-alphabet obstruction on arbitrary amplitudes.

## 3. A sharp finite-state warning: two distant magnitudes meet

On nonnegative integers, the only one-site deterministic quotient of absolute difference is the identity quotient, parity, or the trivial quotient. Indeed, if a compatible equivalence identifies $a<b$, then $d=b-a$ is equivalent to zero. Any positive element equivalent to zero is a period: compare $|(x+d)-d|$ and $|(x+d)-0|$. Take the least positive such $d$; any equivalent pair has difference divisible by $d$ by the Euclidean remainder argument, so the equivalence is exactly modulo $d$. Comparing $|1-0|$ with $|1-d|$ forces $d\mid2$ (the case $d=1$ is trivial). The same argument works within a full finite cap interval, only using the comparisons whose inputs lie in that interval. In particular, cap three has no exact three-state one-site quotient. Registering the mod-three phase at the prime input is arithmetically useful but it is not a mod-three cellular factor.

Even allowing *any fixed-radius* sliding-block encoding into a finite alphabet cannot retain exact zero testing at all future times. For an impulse of amplitude $h$ in an otherwise zero tape, its encoded signature differs from the zero tape at at most $2R+1$ known sites if the encoding radius is $R$. Two different amplitudes $u,v$ have the same signature by finiteness. Add a second impulse of amplitude $u$ at distance $L>2R$; the two local input windows never see both impulses. The two entire encoded tapes are still identical. At the first meeting time $L$, however, the true apex compares the unaltered leading amplitudes, giving $|u-u|=0$ in one tape and $|v-u|>0$ in the other. Both edge rays keep their amplitude because an isolated impulse moves against zeros until the cones meet. No deterministic evolution and decoder from the common encoded tape can produce both outcomes. For amplitudes $0,\ldots,M$, an alphabet of size $K$ must therefore satisfy $K^{2R+1}\ge M+1$. Using even amplitudes gives the same obstruction to reporting merely whether the result is in $\{0,1\}$.

This rules out a fixed, bounded local alphabet as an exact detector for *arbitrary unbounded input*. It does not rule out a multi-cell or variable-length tape encoding such as a Turing machine that compares and subtracts binary integers, a bounded-cap chart, or a restricted prime construction. Those are genuinely different computational models.

### Packing is the missing local update

There is a literal unary-tape implementation. Encode height $h$ by the Ferrers column $U(h)=1^h0^\infty$, filled from the bottom. For two columns, bitwise XOR makes a single interval of ones from height $\min(a,b)+1$ through $\max(a,b)$. Pack it down and one obtains $U(|a-b|)$, exactly the unsigned derivative. The order of these two actions is essential. On three heights, performing two XOR layers *without intermediate packing* leaves $U(a)\oplus U(c)$, of mass $|a-c|$. The true two-step apex is $\min(|a-c|,|a+c-2b|)$. The lost mass is $2\min(|a-b|,|b-c|)$ if the middle height is strictly between its neighbors, and zero otherwise.

Packing cannot have bounded synchronous time in a fixed-radius two-dimensional local simulator of these unary columns. On inputs $(H,H)$ and $(H,H+1)$ the only changed input bit is at height $H+1$, while the correct outputs differ at height 1. A local rule of vertical radius $R>0$ therefore needs at least $\lceil H/R\rceil$ ticks for that bit to respond. Conversely the local traffic rule that moves a 1 down one slot if it sees a 0 beneath it packs a nonempty interval after exactly $m+\lambda-1$ synchronous ticks when it starts above $m>0$ zero slots and has length $\lambda>0$: the $j$th lowest 1 waits $j-1$ ticks and then moves $m$ times. If $m=0$ the block is already packed. This is an exact procedural shape implementation with a necessary running-time cost, distinct from the binary Pascal rule or a bounded-state summary.

## 4. What primes exclude at entry, and what can reappear deeper

Use [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1)'s normalized input $h=g/2-1$ for true prime gaps after 3. Their Cramér-type random result uses independence; their deterministic result identifies long zero blocks and shallow two-value blocks under a prime-gap bound. Neither proves the assertion for the actual primes. The following entry calculation is unconditional:

- For a block $h\in\{0,d\}$, $d\equiv0\pmod3$ makes both possible gaps the same nonzero mod-three step; there is at most one gap starting above 3.
- For $d\equiv2\pmod3$, the $d$-gaps preserve the mod-three residue of a prime, whereas a zero is one fixed-direction nonstationary step. There is at most one zero. For any odd prime $\ell\nmid d+1$ below the starting prime, neither constant flank can contain more than $\ell-2$ gaps: $\ell$ points in the constant-step progression hit zero mod $\ell$. The total length is at most $2\ell-3$.
- For $d\equiv1\pmod3$, the zero and the $d$ must alternate strictly. The second absolute difference annihilates the interior. For any odd prime $\ell\nmid d+2$ below the starting prime, the even and odd prime subsequences both advance by $2(d+2)$, so the length is again at most $2\ell-3$.
  
In particular for $d=2$, $\ell=5$ gives a sharp length of seven, attained by the consecutive primes from $344231$ through $344269$ listed in the replay. That normalized block evolves as
```
2220222 -> 002200 -> 02020 -> 2222 -> 000.
```
The entry restriction does not prevent the same sort of block from forming later.

There is a stronger conditional boundary. Assuming **Dickson's conjecture on admissible linear forms**, for any fixed positive multiple $d$ of 3, every finite binary word can occur doubled and scaled by $d$ at normalized depth two, in some arbitrarily late consecutive-prime segment. To see this, use pairs of raw gaps $(L-d,L+d)$ or the reverse, with $L>d$, $L\equiv d\bmod2$, and $L$ divisible by every odd prime through the number of target prime positions. At a small odd prime the target offsets lie in $\{0,d,-d\}$; this misses a residue and collapses to zero at 3. The offsets are even and larger primes see too few positions to obstruct admissibility. To enforce consecutiveness, for each intervening unlisted offset impose its compositeness on the common starting value using its own prime larger than the entire span. CRT combines those requirements and no target is forced divisible by one of these primes. Dickson now provides arbitrarily large common starts at which all target positions are prime. On normalization the top pattern, up to an additive constant, consists of pairs $d(s_j,1-s_j)$. The first difference has within-pair values $d$ and between-pair values $d(1\mathbin{\oplus}s_j\mathbin{\oplus}s_{j+1})$. The second gives each $d(s_j\mathbin{\oplus}s_{j+1})$ twice; choose the input bits by cumulative XOR of the prescribed word. This proof deliberately does not control how the first prime grows relative to the block length, so it does not meet the large-scale obstruction in Chase–Hunter–Tao or furnish a counterexample to Gilbreath.

**Next prime-side target.** Bound the length and timing of positive-depth normalized $\{0,d\}$ blocks in the actual left-edge cones, not just the top-row blocks or their parity shadows. The one-defect calculation and finite-state obstruction say which marks a viable proof cannot discard; they do not provide that bound.

## Replay

```js
const check=(x,m)=>{if(!x)throw Error(m);};
const T=x=>x*(x+1)/2;
const absD=A=>A.slice(1).map((x,i)=>Math.abs(x-A[i]));
for(let x=-25;x<=25;x++)for(let y=-25;y<=25;y++){
  const u=x+y,q=x-y+1,F=u*q/2,A=u*u-q*q,B=2*u*q,C=u*u+q*q;
  check(Number.isInteger(F)&&F===T(x)-T(y-1),"grid");
  check(A*A+B*B===C*C&&C-B===(2*y-1)**2&&C+B===(2*x+1)**2,"triangle");
  check(Math.abs(T(x+1)-T(x))===Math.abs(x+1),"first difference");
}
for(let m=1;m<=25;m++)for(let u=0;u<=7;u++)for(let v=0;v<=7;v++){
  let A=[u,...Array(m-1).fill(0),v];
  for(let j=0;j<m;j++)A=absD(A);
  check(A[0]===Math.abs(u-v),"two defects");
}
const start=344231,end=344269;
const prime=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(j=>x%j!==0);
const ps=Array.from({length:end-start+1},(_,i)=>start+i).filter(prime);
check(ps.join()==="344231,344237,344243,344249,344251,344257,344263,344269","consecutive primes");
let a=ps.slice(1).map((x,i)=>(x-ps[i])/2-1), rows=[a.join("")];
for(let i=0;i<4;i++){a=absD(a);rows.push(a.join(""));}
check(rows.join("/")==="2220222/002200/02020/2222/000","normalized defect");
console.log("2601 cells, 1600 collisions, prime block verified");
```
