# Why the golden phase tournament has no proper rotational subgroups as its full automorphism group

**PROVED.** Let $\alpha=(3-\sqrt5)/2$. Take vertices $i=0,\ldots,n-1$ and $i\to j$ when $\{(j-i)\alpha\}<1/2$, for $i\ne j$. For $n\ge3$ the full automorphism group is cyclic of order $n$ at odd Fibonacci values of $n$ and trivial at every other $n$. A tournament with the full cyclic group may of course have proper subgroups.

We use the geometric correspondence given in the [phase construction](PHASE.md). Set $\beta=2\alpha$ and put the vertices in circular order of $\{i\beta\}$, representing the unoriented diameter lines. On each successive projective gap record whether its positive lift continues to the selected endpoint of the next diameter or changes sheet. This bit is the parity of $a$ if the positive gap from index $i$ to $i+h$ is $h\beta-a$. Reversing the bit convention everywhere preserves its periods. A cyclic shift preserving the gap bits carries the oriented tournament to itself, and every tournament automorphism gives such a shift. The bit definition across the wrap uses the positive lifted gap, including the wrap across one. The argument below classifies all these periods. The correspondence applies to arbitrary irrational phases as well. In the transitive case the source sees all other selected points within its forward half-turn. The merged circular list of selected points and their antipodes therefore consists of one run of each type. Exactly one projective successor gap changes sheet, so the bit word is primitive, in agreement with rigidity of the transitive tournament.

## The three gaps as a permutation of integer addresses

Bracket $\beta$ by reduced Farey fractions $m/u<\beta<k/v$ using denominators strictly below $n$. Start at $0/1,1/1$. While $u+v<n$, insert the mediant and keep the subinterval containing $\beta$. The stopping fractions have $uk-vm=1$ and $\max(u,v)<n\le u+v$. Indeed the determinant stays one. Any fraction $b/a$ in the open bracket satisfies $a=u(ak-bv)+v(bu-am)\ge u+v$. Thus the construction finds the terminal bracket.

Split integer addresses into consecutive intervals
$$
 L=[0,n-u),\qquad M=[n-u,v),\qquad R=[v,n).
$$
They have respective successor increments $u,u-v,-v$. To prove this, apply the proposed increments. The image intervals are $[u,n),[n-v,u),[0,n-v)$, which form a partition. Write $s=u\beta-m$ and $t=k-v\beta$. The positive displacements of the proposed edges are $s,s+t,t$, and their total length is $vs+ut=1$. Each nonempty permutation cycle winds a positive integer number of times, so there is a single cycle, winding once. Its edges give exactly the positive successors around the circle. The correspondence therefore uses the parities of $m,m-k,-k$ on the three address intervals. Because $uk-vm=1$, precisely one of these integers is even. The bit word is the indicator of one interval up to complementation.

## Periods of any single-interval marking

**PROVED.** For any positive coprime $u,v<n\le u+v$, take the cyclic successor $S$ above and mark just one of $L,M,R$. For these parameters the same cycle property follows by viewing $S$ as the first-return map of rotation by $u$ on $\mathbb Z/(u+v)$ to the prefix $[0,n)$. If the word is constant its rotation group has order $n$. For a nonconstant word the order is

| Marked interval | Order of its rotations |
|---|---:|
| $M$ | 1 |
| $L$ | $u$ when $u$ divides $n$, and 1 otherwise |
| $R$ | $v$ when $v$ divides $n$, and 1 otherwise |

For $M$, a single rotation by $u$ gives the successor except on $M$, where the first step enters $[n,u+v)$ and the second returns. If the bit word has period $p$, all length-$p$ windows contain the same number $b$ of marks. Consequently $S^p$ acts everywhere as translation by $(p+b)u$ modulo $u+v$. This translation preserves $[0,n)$. A proper nonempty interval on a finite directed circle has trivial translation stabilizer, because it has a unique entrance. Hence $S^p$ is the identity. The case $n=u+v$ has $M$ empty, so a mark on $M$ gives a constant word.

For $L$, organize the addresses into stacks
$$
 r,\ r+u,\ \ldots,\ r+u\lfloor(n-1-r)/u\rfloor,\qquad 0\le r<u.
$$
Each step except the last in a stack is an $L$ step. Its top steps to the bottom of stack $r-v\bmod u$, since the images of $M$ and $R$ cover precisely $[0,u)$. The stacks are therefore read in cyclic steps of $-v$ through all residues. Their lengths are $\lfloor n/u\rfloor$ or one more. The long stacks are exactly $r\in[0,n\bmod u)$. A rotation of the word maps ends of stacks to ends of stacks, hence shifts stack labels by a fixed residue. When $u\nmid n$ the unique entrance to the long-stack interval forces this residue to be zero. Fixing one stack end fixes the entire cyclic word pointwise. If $u\mid n$ all stacks have identical lengths. Their $u$ ends determine the exact order $u$ of the rotation group. Reflecting addresses by $i\mapsto n-1-i$ exchanges the roles of $L,u$ and $R,v$, proving the last row.

## The golden arithmetic selects the rigid cases

The continued fraction of $\beta=3-\sqrt5$ is $[0;1,3,4,4,4,\ldots]$. After the first two quotients the complete quotient is $2+\sqrt5=4+1/(2+\sqrt5)$. Write $p_i/q_i$ for the convergents, starting with $0/1,1/1,3/4,13/17$. Every positive convergent numerator is odd, by the recurrence with coefficient 4.

For $n\ge3$, the terminal bracket has distinct denominators. Its smaller denominator belongs to a positive convergent. Indeed the successive mediant brackets keep one convergent $p_i/q_i$ fixed while the opposite fraction runs through
$$
 (p_{i-1}+j p_i)/(q_{i-1}+j q_i),\qquad 1\le j\le a_{i+1}.
$$
This follows by writing $\beta$ as that same fraction with $j$ replaced by its complete quotient in $(a_{i+1},a_{i+1}+1)$. At $j=a_{i+1}$ the opposite fraction is the next convergent and the roles exchange. Every intermediate denominator exceeds $q_i$. Initially, the first split for $n=3$ already leaves $1/2,1/1$, so the exceptional convergent $0/1$ never supplies a terminal fraction here.

If $m$ or $k$ is even, the marked interval is respectively $L$ or $R$. Its denominator $q$ is the larger denominator, by the preceding oddness. Consequently $q<n\le u+v<2q$ and $q$ cannot divide $n$. The table gives trivial symmetry. If $m$ and $k$ are both odd, $M$ is marked. Its word is primitive unless $n=u+v$, when it is constant and all $n$ rotations occur. This closes the proper-rotation case.

For completeness the constant case arises exactly when the mediant at denominator $n$ has even numerator. At $n=3$ the mediant is $2/3$. For all later such mediants the above intermediate fraction has $i\ge2$, $1\le j\le4$ with $j=1$ or $3$, since both adjacent convergent numerators are odd. For $i\ge1$ one has $q_i=F_{3i}/2$ by the order-two recurrence $q_{i+1}=4q_i+q_{i-1}$ for $i\ge2$ and the initial values $1,4$. Thus $q_{i-1}+q_i=F_{3i-1}$ and $q_{i-1}+3q_i=F_{3i+1}$ for $i\ge2$. Since $F_j$ is even exactly when $3\mid j$, these are exactly the odd Fibonacci sizes from 5 onward. The empty and singleton tournaments have one automorphism, as does the two-vertex tournament.

## Exactly which irrational phases allow intermediate symmetry?

**PROVED.** For every irrational $0<\beta<1$ and the tournaments with $\alpha=\beta/2$, the complete list of sizes having nontrivial proper rotation symmetry is
$$
 n=(s+1)q_i,\qquad p_i\text{ even and positive},\qquad 1\le s\le a_{i+1},
$$
where $p_i/q_i$ ranges over the convergents of $\beta=[0;a_1,a_2,\ldots]$. At that size the full group has order $q_i$.

An even positive convergent numerator has odd denominator $q_i\ge3$. With opposite bracket denominator $v=q_{i-1}+s q_i$, the threshold $n=(s+1)q_i$ satisfies $v<n<v+q_i$, so these are the terminal brackets. The even numerator marks the interval whose associated denominator is $q_i$. The stacks therefore have equal lengths, giving order $q_i$. Conversely any nonconstant imprimitive word from the table has its even numerator on a denominator $q>1$ dividing $n$. This must be the smaller denominator because $n\le u+v$. The smaller is a convergent as in the bracket argument above; the only initial exception is $0/1$, whose stack count gives trivial symmetry. The opposite denominator is $q_{i-1}+s q_i$ as stated, and $n$ is the unique multiple of $q_i$ in the terminal interval. This proves both directions.

It follows that rigid or full rotation groups at *every* size occur exactly when $a_2$ is odd and $a_j$ is even for every $j\ge3$. Indeed $p_0=0,p_1=1,p_2=a_2$, and two consecutive odd convergent numerators produce another odd numerator precisely at an even partial quotient. The permitted phase family is uncountable, since its even tail may vary freely. It has Lebesgue measure zero. After any fixed continued-fraction prefix, the subinterval for next digit 1 has relative length $q_i/(2q_i+q_{i-1})\ge1/3$, from the consecutive-convergent determinant. Restricting every subsequent digit to be even retains at most $(2/3)^h$ of the prefix interval after $h$ steps. Almost every phase actually has *infinitely many sizes* of proper symmetry. If it had only finitely many, eventually every positive convergent numerator would be odd, requiring all subsequent digits to be even. The countable union over such finite prefixes still has measure zero.

**Density across sizes.** For every fixed irrational phase, a natural density one of the sizes have trivial automorphism group. Proper symmetries have the size formula above. Full symmetry requires the denominator of a mediant, so its sizes lie among $q_{i-1}+s q_i$ with $1\le s\le a_{i+1}$, apart from initial boundary cases. For either type the packet at $i$ contributes at most $X/q_i$ sizes through $X$. Every fixed number of initial packets is finite. The upper density of all nontrivial symmetries is consequently at most $2\sum_{i>I}1/q_i$ for every $I$. The denominator recurrence gives $q_{i+2}\ge q_{i+1}+q_i$, hence these tails tend to zero. Thus sparse symmetry sizes can be infinite even as their frequency tends to zero.

## A phase with genuine intermediate symmetry

For $\beta=\sqrt2-1$, take $\alpha=\beta/2$ and $n=10$. The bracket is $2/5<\beta<3/7$ with determinant 1 and denominator sum 12. Here $L$ is marked, $u=5$ divides 10, and the five stacks all have length two. The indicator alternates. The tournament has automorphism group of order **5**, generated on the original addresses by $(0\ 3\ 1\ 4\ 2)(5\ 8\ 6\ 9\ 7)$. This distinguishes the particular continued fraction of the golden slope from the common geometric reduction.

**FINITE-EXACT checks.** Run `python3 -B rigidity_check.py` in this directory. It tests the three-interval table for every admissible coprime pair through $n=60$, the golden bracket characterization through $n=4096$, the proper-order formula on 100 rational test slopes of denominator 101 through size 60, and the action of the displayed generator on all 45 arcs of the alternative phase. A slope of denominator 101 has no ties between its projected addresses in that test range.
