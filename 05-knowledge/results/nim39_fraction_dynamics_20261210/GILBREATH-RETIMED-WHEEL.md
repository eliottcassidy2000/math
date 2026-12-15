# First failure of weight six through any odd wheel

**PROVED for synthetic tapes.** Fix any odd $M\ge3$. The [retimed first failure](GILBREATH-RETIMED-SIX.md) accepts a different pair of inverse rows such that all labels $p_{i+1}=p_i+2g_i$ are coprime to $2M$ for a suitable odd starting label $p_0$. We still have $g_0=1$. We can take $M$ growing with the parameters as specified below. For the wheel $M=105$ we also give a separate lift with the literal beginning $3,5,7$, after which every label is coprime to $210$.

On each lift the first nonbinary wall height is two, at $n=(S+2)Q+2$. Its **actual** winner pays only at $1,2,Q+2,(S+1)Q+2$, with paid Nim weight six. There is no coprimality claim for the three initial labels in the anchored version. Neither construction makes the labels consecutive primes. The last section gives a quantitative prime obstruction even to changing a fraction of the tape.

## Arbitrary wheel with a free translation

Keep the notation and construction of $w$, $S=2^m-1$ and the spaced second row $b$ of [the bounded example](GILBREATH-RETIMED-SIX.md). Require the first triple to be $101$. Thus $w$ begins $1,2,4,1$. Take $L$ equal to $M$ or $3M$, whichever is one modulo four. Let $Q$ be **any** dyadic at least $\max(8,m,L-1)$. Write $G=2L$.

Choose $a$ modulo $M$ such that all of
$$
        a+2x(x+1)\ (x\in\mathbb Z),\qquad
        a+2e\ (e\in\{2,-4,-1,5,6\})
$$
are units. At primes $3,5,7,11$ take respectively $1,4,5,3$, as substitution shows. For any prime $q\ge13$, $-2x(x+1)$ occupies just $(q+1)/2$ residues by completing the square. The other five exclusions leave at least $(q-1)/2-5>0$. Lift to each prime power arbitrarily and use the Chinese remainder theorem. Take $p_0$ positive odd congruent to $a-2$.

Construct $g$ directly with $g_0=1,g_1=2$ so $v_0=1$ for $v=Dg$. The entries $v_{jQ+1},\ldots,v_{(j+1)Q}$ have one common magnitude $V_j$ except that the very last block has just one entry. Set
$$
             V_0,V_1,V_2,V_3=2,4,0,1.
$$
For $j\ge4$, move from $V_{j-1}$ to $V_j$ on the square with vertices $1,2,5,6$. When $w_j=1$ interchange $1,2$ or $5,6$. When $w_j=4$ interchange $1,5$ or $2,6$. In particular $|V_j-V_{j-1}|=w_j$ always, and $|V_0-v_0|=1$. Thus the desired magnitudes give $Dv=b$. It remains to select the signs of the increments of $g$.

* In the first block take $L-1$ increments of $+2$, so the gap reaches $G$. Starting with $p_1\equiv a$, adding twice the successive gaps $2,4,\ldots,2L$ visits exactly the indicated quadratic residues $a+2x(x+1)$ for $1\le x\le L$. The last label is $a$ modulo $M$.
* At gap $G$ and current label $a$ use four successive increments of the gap
  $$
                     e,-e,-e,e.
  $$
  Since $M\mid G$ the new labels are $a+2e,a+2e,a,a$ modulo $M$, and the gap returns to $G$. Take $e=2,-4,0,-1,5,6$ at magnitudes $2,4,0,1,5,6$ respectively. Complete the first block with these cycles ($4\mid Q-L+1$), use them for all further full blocks, and take just the first increment in the final block.

All gaps are positive since $G\ge10$, and none exceeds $G+6$. The mean is $\asymp M$ since after the initial ramp every gap is $G+O(1)$. For example one can take $M\asymp m$, $Q\asymp m$, giving mean and maximum of order $\log n$. By taking a sufficiently small initial odd primorial and multiplying by an odd factor to this size one can include all odd primes up to a small constant times $\log\log n$, as in the [earlier wheel lift](GILBREATH-WHEEL-LIFT.md).

**Why the zero block does not erase a payment.** On the compressed tape $c_1=1,c_2=0$. The winner ending in column two at time $S$ cannot use the four at index two at time zero. It would have to stay at column two throughout, whereas that column vanishes at time two. The selected four therefore has index $j\ge4$, and both $V_{j-1},V_j$ are positive. After expansion the actual winner pays at date two there, and pays at date one by positivity of $g$. The later route is unchanged. The first two wall entries are both one. The previous disjointness, rank, shallow gcd and turn conclusions still hold for typical choices with $M=O(m)$ and $Q\asymp m$. Fixing one triple costs just a factor two in exceptional probabilities.

## Fixing the initial label for the wheel through seven

Take $Q\ge128$ dyadic. Now $p_0=3$, $g_0=g_1=1$, $v_0=0$, so the first labels are $3,5,7$. The magnitudes $V_0,V_1$ are $1,3$. Continue on the square $2,3,6,7$, moving by one or four as prescribed by $w_j$ from $j=2$ onward. These are all positive. The first two wall entries are one and zero.

Here are finite instructions to reach a repeatable state. Starting from label 7 and gap 1, take unit increments of the gap with the signs
$$
        (+,-,+,-,+^3,-^2,+^3,-,+,-^3,+^3,-,+,-,+^{70},-,+^{33},-).
$$
Exponents denote repetition. The 128 increments end at gap 105 and label 13 modulo 105. The [integer check](gilbreath_retimed_wheel.py) verifies each label by updating $g\gets g\pm1$, $p\gets p+2g$ and taking the gcd with 105. Fill the remaining positions as before, now using the following eight-step cycles of increments of magnitude $V$ and taking the first step alone for the final block.

| $V$ | signs | successive residues mod 105 |
|---|---|---|
|1|$-++--++-$|11, 11, 13, 13, 11, 11, 13, 13|
|2|$+--++--+$|17, 17, 13, 13, 17, 17, 13, 13|
|3|$+--++--+$|19, 19, 13, 13, 19, 19, 13, 13|
|6|$-+-++-+-$|1, 1, 94, 94, 1, 1, 13, 13|
|7|$-++--++-$|104, 104, 13, 13, 104, 104, 13, 13|

Each returns to gap 105, and no gap exceeds 112. Here every four has a positive payment at step two. This version needs no restriction on the first triple.

**FINITE-EXACT.** Run `python3 -B gilbreath_retimed_wheel.py` with NumPy. The checker verifies all labels, $D^2g=b$ and the literal winner for six examples through depth 8,450. In the anchored example at depth 2,178 the payments are 105, 2, 1, 1 at dates 1, 2, 130, 2,050. Two larger cases, $M=1155$ and $15015$, check the labels and inverse rows only.

## Consecutive primes exclude even a sparse repair of these lifts

**PROVED using the [prime tuple sieve (3)](GILBREATH-RARE-CUTS.md#counting-the-free-cuts).** Among the first $N$ actual prime half-gaps, only $o(N)$ positions have $A(2,i)=0$. Indeed set $D=(\log N)^{4/3}$. By telescoping and the prime number theorem, triples containing a half-gap above $D$ cost $O(N(\log N)^{-1/3})$ positions. For the others write $x,y,z$ for the three gaps. The equation $|x-y|=|y-z|$ gives $z=x$ or $z=2y-x$, leaving $O(D^2)$ tuples of four prime offsets. For $Y\asymp N\log N$ large enough to cover the labels, discard starts below $\sqrt Y$. The cited bound with four offsets costs $\ll Y(\log\log Y/\log Y)^4$ per tuple. In total this is $O(N(\log N)^{-1/3}(\log\log N)^4)=o(N)$.

At most $1/Q+O(1/n)$ of the second row in these lifts is nonzero. Each changed input gap can affect just three second-row sites. Thus in the growing-$Q$ regime at least $(1/3-o(1))n$ gap substitutions are necessary to match the actual prime prefix. This rules out the whole realization, with no assumption on which path survives the substitutions. A single exceptional path with the same four dates need not force the rest of that sparse second row.
