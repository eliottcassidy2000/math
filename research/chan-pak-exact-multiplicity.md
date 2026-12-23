# A multiplicative transfer inside the zero-error fiber

**PROVED with finite certificates.** For the 415-digit prime
$$
                  p=187\cdot 5^{167}+4992\cdot 2^{1366}
$$
each of $p,7p$ has at least **89,376 distinct ordered pairs of primitive tournament ports** with exact discrepancy $e=0$. Both inputs have $G=1$. Each target also has more than $7\cdot10^{164}$ nonisomorphic strong witnesses, all at a single order per target. These are separate lower bounds. Several port pairs can describe the same unmarked host and many hosts can share a single pair.

**PROVED.** For arbitrarily large odd $N$ with no prime divisor below any prescribed fixed bound, both $N,7N$ have $\gg (\log N)^{351}$ such primitive port pairs and at least $N^{1.07}$ nonisomorphic strong witnesses each. The unbounded family is not proved prime. These are targeted lower bounds on a special set of answers, not an all-prime theorem.

## The zero-preserving operation

Use the [one-reversed-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale) with the added left sink. Write a port as $(h,u)$, the Hamilton count and the count of two ordered paths covering the vertices with first possibly empty and second starting at the root. An ordinary block $C$ has counts $g=H(C)$ and $f=P_C(2)$, the two-slot count allowing either slot empty. The ordinal extension $A\to C$ keeping its root in $A$ has port
$$
                           (hg,uf).
$$
Indeed both paths restrict to a port split of $A$ and each may continue independently in $C$. This generalizes the [ordinal product and return-ring multiplicities](../05-knowledge/results/chanpak_return_ring_order_intervals_20261209/README.md).

In particular for a second port $(b,v)$ we can move the same factor across the join:
$$
                      (hg)b+2(uf)v=h(bg)+2u(vf).
$$
Both summands are preserved separately. On a fixed ordered word of blocks, each subset assignment is a vertex of a cube. Reversing one assignment divides two coordinates on one side and multiplies two on the other. After forgetting the assignment, the whole cube lies in one summand fiber. Unlike moving between residues, this move preserves the integer discrepancy itself. To use it at zero one needs a seed equality.

## Two seeds and a backward test

Start on the left with a single source as root, followed by any left-assigned blocks, then a tail $T$. Start on the right with a rooted block $B$ and append any right-assigned blocks. The table uses outgoing-neighbor masks with vertices starting at zero.

| lane | tail $T$ | $(g_T,f_T)$ | $B$ | root | $(b,v)$ | $P_B(2)$ |
|---|---|---|---|---:|---|---:|
| ordinary | transitive triple | $(1,8)$ | $(190,188,248,80,224,200,3,72)$ | 5 | $(187,312)$ | 3736 |
| sevenfold | $(46,60,56,48,1,16)$ | $(17,224)$ | $(118,60,88,113,96,68,2)$ | 6 | $(77,78)$ | 1048 |

Write $g,f$ for the products of the ordinary counts of **all** assigned blocks. The individual summands are
$$
      (187g,4992 f),\qquad(17\cdot77g,2\cdot224\cdot78 f)
                   =7(187g,4992 f).
$$
This is a degenerate Cramer system in the two product coordinates. The rows $(187,4992)$ and $(1309,34944)$ have zero wedge, exactly what is needed for a common two-parameter identity at $N,7N$. In general two nonparallel rows $(a,b),(c,d)$ and prescribed answers $N,7N$ would force $(g,f)=N(d-7b,7a-c)/(ad-bc)$. A fixed nonzero determinant and unbounded prime $N$ then force a common prime factor in both integral coordinates, since the denominator is fixed. This rules out primitive products. For parallel rows, compatibility forces the second row to be seven times the first and leaves one coefficient free.

The right seed $B$ is strong in each row. The reversed root edge closes a strong host because the source reaches every vertex via the left sink if needed, and every other vertex can reach the right root through the converse of $B$. The inputs themselves need not be strong. The ordered assignments preserve blocks as homogeneous pieces, including those moved to the right after taking converse. Coprimality of the ordinary $H,P(2)$ of each whole input implies $G=1$ by the [content criterion](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).

For a prescribed $N$ work backward. Test $187g<N$ and $187g\equiv N\pmod{4992}$. Then require the two multiplicative coordinates
$$
             \left(g,\frac{N-187g}{4992}\right)
$$
to occur as a product of available block pairs. Given the exponents of such a product the transfer already gives a count in the **centered** fiber. In particular take $t$ copies of the strong block $(2,12,9,1)$, of counts $(5,32)$, and $s$ singletons of counts $(1,2)$. The test asks whether $N-187\cdot5^t=4992\cdot2^d$ with $d\ge5t$. This is an exact equivalence for this template. Then $s=d-5t$ and at least $(t+1)(s+1)$ distinct port pairs occur in each lane. The left height recovers the number of left four-vertex blocks and the second coordinate then recovers the number of left singletons. Every assignment gives primitive ports and $G=1$, by coprimality in the table and the fact that 5 divides none of the displayed $v,P_B(2)$.

Putting every assigned block on the left gives at least $\binom{t+s}{t}/3$ nonisomorphic hosts. Deleting the marked left source exposes the ordinal word, followed by the fixed tail, the singleton sink and the converse right seed. The ordered strong components of this deletion recover the word by removing the known suffix. In the unmarked host the source has indegree one. At most three vertices can have indegree one since $r$ such vertices already contain $\binom r2$ arcs. This proves the division by three.

For the prime in the statement $t=167$, $s=531$, so the two host orders are $4t+s+13=1212$ and $4t+s+15=1214$. The [checker](../04-computation/experiments/chan_pak_exact_multiplicity.py) applies PARI/GP's primality test `isprime` and verifies the masks, two direct small joins, both one-block transfers and the integer lower bound.

## A simultaneous large-fiber theorem

Use the singleton and the following alphabet of strong tournaments of order nine, counting each isomorphism type once. Take $400<g\le4000$ prime and require $f$ to be coprime to $11\cdot17$, with each of its prime factors either at most 400 or greater than 4000. These conditions give full cross-coprimality between all $g$ and $f$. The [enumerator](../04-computation/experiments/chan_pak_exact_multiplicity.cpp) tests the equivalent condition that $g\le4000$ has no divisor from 2 to 400, since strength excludes $g=1$. The finite results are

* 26,117 admissible nine-vertex types. Four have $5179\mid f$.
* Including the singleton, $\sum_i f_i^{-1.07}>1$. Rounding down each summand to nine decimal places gives $1.001782147$.
* There are 350 different primes $g$ represented by a type with $7\nmid f$ and $\gcd(g,3736\cdot1048)=1$.

Pick one representative for each of these 350 primes. Allow those representatives and singletons to move. Keep all other letters on the left. The two right heights $187,77$ are coprime to all **moved** $f$'s. All $g$'s are coprime to both $v$'s, and the moved $g$'s are additionally coprime to both right $P_B(2)$ counts. At the left the extra 17 in the sevenfold lane is coprime to every $f$, and the tail $f$'s are supported on 2 and 7. Thus all ports stay primitive with $G=1$.

Choose positive rational proportions $a_i$ summing to one with
$$
            -\sum a_i\log a_i>1.07\sum a_i\log f_i.
$$
Indeed the normalized weights $f_i^{-1.07}$ give strict inequality by the sum above, then use continuity. Clear denominators and multiply all multiplicities by an integer $m$. Define $N=187g+4992f$. The number $n$ of assigned letters is comparable to $\log N$ since $g_i\le f_i$ and $2\le f_i$ on a finite alphabet. Each movable letter occurs $\gg n$ times. The left height determines the 350 exponents by unique factorization after removing fixed factors. The left second coordinate determines the remaining singleton exponent. Thus there are $\gg n^{351}$ distinct port pairs at each target. With all letters on the left, the same deletion argument gives at least one third the multinomial coefficient in distinct strong hosts. Its logarithm is $-n\sum a_i\log a_i+O(\log n)$ by Stirling, while $\log N=n\sum a_i\log f_i+O(1)$. This proves the $N^{1.07}$ bound at both targets.

Finally let $m$ be a multiple of $\ell-1$ for every odd prime $\ell$ up to a prescribed bound. The numbers $187g$ and $4992f$ are coprime. For a prime dividing either summand the other is a unit. Otherwise Fermat's theorem gives $N\equiv187+4992=5179\pmod\ell$. The sole possible exceptional prime, 5179, divides $f$ by the census, hence is already excluded. The bound may be arbitrarily large, but it does not grow fast enough here to prove infinitely many prime $N$.

**Reproduction.** With nauty's `gentourng` and PARI/GP installed, run from the repository root

```sh
c++ -std=c++17 -O3 04-computation/experiments/chan_pak_exact_multiplicity.cpp -o /tmp/cp-exact
gentourng -q 9 | /tmp/cp-exact | python3 -B 04-computation/experiments/chan_pak_exact_multiplicity.py
```

**OPEN.** The backward product test is sufficient, and necessary only within this family. In fact the finite alphabet gives only polynomially many possible answer heights in $\log X$ through $X$ by counting exponent vectors. The point is to amplify an exact hit without shifting it. Most prescribed primes need a different mechanism for the first hit.
