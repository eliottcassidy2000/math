# Which two arms carry a marked gain unchanged?

**PROVED.** Every single-arc edit of every finite tournament has a two-arm extension carrying the exact same signed gain at infinitely many different ordinary heights. The addresses lie on at most four arithmetic rays, one per parity pair. On the original $1021\to1121$ flip the entire answer is $x=2y$. Its ordinary lower height changes under another doubling by an explicit multiple of the [Pollock correction](chan-pak-pollock-and-the-ternary-ladder.md), with one parity term.

The concurrent [binary contact windows](chan-pak-binary-contact-windows.md) give the balanced $1021$ family and congruence estimates. Here we use their ordinal transfer to classify the arms for an arbitrary **marked arc**, get an integer inverse test and identify the doubling law. The contrasting [delayed-prefix family](chan-pak-contact-flip-family.md) moves the edit inside the ordinary block.

## A classification by two endpoint counts

Let $H$ count directed Hamilton paths, counting the empty path once. Designate one endpoint of the changed edge as $b$ and write $C$ for the rest. Orient the edit from $v\to b$ to $b\to v$ and denote the change by $g$. Reverse the sign for a reversed edit. Take transitive arms $X\to C\to Y$ with $X\to Y$. Against $b$ use win bits of $b$ reading $x$ in binary along $X$, most significant first. Along $Y$ reverse and complement the bits of $y$. Use empty expansions for zero. Leading zero padding only adds sources or sinks.

Let $h=H(C)$ and $K$ count ordered partitions of $C$ into two directed paths with empty paths allowed. Use the following four restrictions separately.

* $L$ counts such partitions with the first path ending at a loss of $b$.
* $R$ counts those with the second path starting at a win of $b$.
* $\alpha$ counts full paths of $C$ starting at a win of $b$.
* $\beta$ counts full paths of $C$ ending at a loss of $b$.

Write $\epsilon_x=x\bmod 2$ and $P(0)=0,\ P(2q+j)=P(q)+j(q+\epsilon_q)$ for $j=0,1$. In this notation the ordinary transfer in [binary contact windows, (2)](chan-pak-binary-contact-windows.md#why-the-extra-zero-works) is
$$
 H(x,y)=H(0,0)+(L+h)x+(R+h)y+Kxy-h(P(x)+P(y))-\alpha\epsilon_x-\beta\epsilon_y.       \tag{1}
$$
Indeed the two complementary endpoint counts used there are $h-\alpha,h-\beta$. No assumption on the internal orientation of $C$ is needed.

Define $E,S$ by requiring respectively the first slot to end at $v$ or the second to start at $v$. Define $A,B$ by requiring a full path to start or end at $v$, respectively. The changes in $(L,R,\alpha,\beta)$ are $(-E,S,A,-B)$. Thus
$$
 \boxed{\Delta H=g-Ex+Sy-A\epsilon_x+B\epsilon_y.}              \tag{2}
$$
Both $E,S$ are positive by taking the singleton $v$ and a path on the complement. A tournament has a path by inserting successive vertices before the first vertex they beat, appending when there is none.

On writing $x=2m+i,\ y=2n+j$, equality to $g$ holds precisely when
$$
  2(Sn-Em)=(E+A)i-(S+B)j .
$$
For $d=\gcd(S,E)$ the right side must be divisible by $2d$. This suffices since a Bézout solution can be translated by $(S/d,E/d)$ until both entries are nonnegative. All solutions in that parity class form one ray. In particular $(x,y)=2t(S/d,E/d)$ always works. The height on each ray grows as $4KSE\,t^2/d^2+O_C(t+1)$ by $0\le P(x)\le x$ from its recurrence. This gives $\Theta_C(\sqrt X)$ distinct heights up to $X$ for a fixed edit. For the lower bound sample with a sufficiently large fixed stride so the quadratic gaps exceed both linear errors. At positive addresses on both arms the board is strong since $b$ beats the first vertex and loses to the last, closing a spanning cycle.

This applies in particular to each individual edge certificate for the [three Pollock gains](chan-pak-two-apex-pollock-staircase.md). The extension keeps the gain, with no assertion that it keeps a prescribed residue of its lower height.

## The original contact and the Pollock ladder

Use letters $2u+v$ for wins of $a,b$, with $a\to b$. Take $C$ to consist of the four chain sites and $a$. For $1021$ and $1121$ the rows $(h,K,L,R,\alpha,\beta,H(0,0))$ are respectively
$$
 (3,48,30,27,3,2,23),\qquad(3,48,24,39,3,2,25).
$$
These are obtained by cutting each permutation of five vertices at every slot, retaining paths on both sides and testing the endpoints. The change is $2-6x+12y$. The necessary and sufficient doubling of the right address is the extra binary zero of the concurrent construction. At $x=2y$ write the lower height as
$$
 M(y)=23+192\binom{y+1}{2}-6P(y)-2\epsilon_y .
$$
The upper one is $M(y)+2$. This includes $y=0$ without padding. The central triangle on site 3, site 4 and $a$ gives the three paths of $C$. Both initial boards are strong since $b$ beats the first site and site 4 beats $a$.

**Quotient zero test.** For $T\ge23$ choose the least $y\ge0$ satisfying $96y(y+1)\ge T-23$. Then $T$ occurs as a lower count in this entire two-arm family if and only if
$$
 96y(y+1)-(T-23)=6P(y)+2\epsilon_y .
$$
Indeed $M(y)$ is in the interval ending at $23+96y(y+1)$ of width at most $6y+2$. For $y>0$ the preceding upper endpoint is $192y$ lower. Thus the candidate is forced by size even before any residue is read. One may equivalently compare the two deficits modulo any integer greater than both. At $T=61$ the candidate is $1$, and the deficits are $154$ and $2$. Even combining all rungs cannot fix this miss inside this particular family.

**Exact link to doubling.** For $F(y)=45y(3y+1)/2-1$ one has
$$
 \boxed{15\big(M(2y)-M(y)-2\epsilon_y\big)=64\big(F(y)+1\big).}
$$
The entire nonlinear bit term cancels since $P(2y)=P(y)$. The remaining difference of triangular terms is $96y(3y+1)$. This works on every integer, including the ladder $y\mapsto3y+1$, independently of whether $F(y)$ itself is a path count.

| $y$ | $y+1$ | $F(y)$ | $M(y)$ | $M(y+1)$ |
|---:|---:|---:|---:|---:|
| 3 | 4 | 674 | 1161 | 1943 |
| 10 | 11 | 6974 | 10571 | 12645 |
| 31 | 32 | 65564 | 95073 | 101399 |

**FINITE-EXACT.** At $y=2,14,18,56$ both heights are prime, starting at $599,20147,32831,306419$ respectively. Run `python3 -B 04-computation/experiments/chan_pak_1021_transport.py`. The [checker](../04-computation/experiments/chan_pak_1021_transport.py) uses trial division, verifies the two profiles, checks both words for $0\le x,y<32$, and compares (1) to direct adjacency counts for all labeled $C$ of orders one to three, all masks and $0\le x,y<4$.

**OPEN.** The fixed-core rays and the [residue windows](chan-pak-binary-contact-windows.md) do not give arbitrary prescribed heights. The ray equation forces the exact gain by sacrificing freedom in the addresses. A proof of Chan–Pak needs a construction that also controls the common count.
