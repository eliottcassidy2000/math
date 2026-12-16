# Optimal odd-wall resets: a virtual bound and a physical 7→8 gap

**Proved for synthetic bounded tapes.** The [cap-four colour lemma](gilbreath-cap-four-maximal-colour-and-odd-wall-reset.md), [cap-eight ordered reset](gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md), and the [even first-zero criterion](gilbreath_terminal_gap_first_zero_synchronization_20261214.md) separate synchronization from an actual first visit. Here the question is optimal synthesis: how many even companion cells can force *every* initial odd height in 1,3,…,M−1 to land at 1? M is even. The even top collar is chosen, independent of the unknown initial height; each actual companion must come from its one absolute-difference triangle. No prime-gap boundedness is assumed.

## The virtual bound is exact if drivers are independently selectable

Let even drivers c lie in [0,D] with D even. The image of any interval of odd states (step size two) under F_c(x)=|x−c| is another such interval. For k states, at most floor(k/2) pairs merge, and at most c/2 pairs merge because each pair needs an odd member strictly below c. Thus the next cardinality is at least max(ceil(k/2), k−D/2). For an anchored interval 1,…,2k−1, taking c=2 min(floor(k/2),D/2) attains equality and leaves the interval anchored at 1. Consequently the exact virtual capacity, i.e. the largest permissible number of initial states after R moves, satisfies

    q_0=1, q_(R+1)=q_R+min(q_R,D/2).

Put P equal to the largest power of two <=D and r=log_2 P. This says q_R=2^R for R<=r, and q_(r+t)=P+t D/2. At the saturated capacity P+tD/2, a length-r+t reset forces the driver word
`D repeated t times, then P,P/2,…,2`.
For the first t steps each must lose D/2 states or the remaining capacity is exceeded; that requires c=D. At exactly P remaining states, every subsequent move must halve the cardinality, forcing its centered even driver.

## Physical equality under a power-of-two ceiling

If D itself is a power of two and M>=D, put t=ceil(M/D)−1. The exact **physical** minimum is
`t+log_2 D−1`.
Use the even top collar `(D,0 repeated t−1 times,D/2,D/4,…,2)` when t>=1, and the geometric tail alone if t=0. The left edge of the even companion triangle is exactly `D repeated t times,D/2,D/4,…,2` until the reset. For the geometric tail, adjacent differences expose its next half at each depth, and with zero continuation the rest of the left edge is in {0,2}. Prefixing zero cells delays the early geometric left edge by exactly one per zero: a zero edge stays zero up to the arrival of the first nonzero A, then against A/2,A/4,… it itself gives A/2,A/4,… . The first top D rides a constant run of these zeros, then folds against D/2, D/4,… to expose the desired driver halving schedule. With zero continuation this construction holds the wall at 1 forever. This persistence is a property of the selected top collar and continuation, not of arbitrary cap-eight inputs after a first reset.

In particular if the permitted even-top ceiling is M (no extra restriction), the exact reset depth is ceil(log_2(M/2)), using a geometric collar inside the bound. If M is a power of two the optimal schedule is unique at the *driver* level, not at the level of top rows. Inverse right-edge branching gives 1, 2, 6, 32, 282, 4,148, 102,488, 4,264,136 distinct minimum-length physical top collars under caps M=4,8,16,32,64,128,256,512, respectively. The recurrence below specifies what is counted.

## A real obstruction from shared ancestors at non-dyadic ceilings

In the saturated virtual word with t>=1, the first t copies of D force the even top prefix `D,0^(t−1)`: a single new top entry must be zero to leave the preceding maximum at the edge. The next driver P forces the next top entry A=D−P. If the following even top entry is b, the adjacent edge seen by the P wall has value F_A^(t−1)(|b−A|); indeed each leading zero turns a first two-entry emerging left edge (A,B) into (A,|A−B|) one row later. Because 0<=b<=D and A<P, this value is <=P. The target next driver P/2 requires this adjacent value to equal P/2 (the other possibility 3P/2 is out of range).

When 0<A<P/2, reaching P/2 through t−1 folds by A requires the unique initial value P/2+(t−1)A. Hence **the saturated virtual bound cannot be realized physically if (t−1)A>P/2**. This yields an infinite family of strict gaps. It is independent of a modular parity check or of whether an individual anchor already visited 1.

Concrete sharp case: wall cap M=56 and even-top ceiling D=10. Seven virtual steps require (10,10,10,10,8,4,2). The first five fix the top prefix (10,0,0,0,2). For any next even b<=10 the next driver is 6 or 8, never 4. Therefore seven physical steps are impossible. Eight suffice, using the legal top collar (8,0,0,0,0,0,4,2), which gives drivers (8,8,8,8,8,8,4,2). This is a sharp distinction between a column of individually allowed integers and a column that can actually share a single triangle.

### Counting the dyadic minimum collars

Divide even top values and driver targets by two. For cap M=2^(r+1), let q=M/2. Start with right edge (q/2). To append an even top cell record the new right edge backwards, starting at the prescribed target q/2^(j+1) at step j. If the old right edge value at depth i is u and the new value at i+1 is v, the new value at depth i must be either u+v or u−v in [0,q], identifying duplicates at v=0. Iterate back to the top and retain each right edge. Retain each right edge with its multiplicity (one entry per parent path). Distinct top collars count separately even if they ever produce identical right edges.

### Parity-only limitation

If all even top values are multiples of d, then all companions are too. For fixed time and any odd x the output modulo 2d is plus or minus x plus the same common shift d·(sum c_i/d mod 2). Indeed the quotient's sign is irrelevant modulo two at each fold. Thus two anchors can meet only if x=±y mod 2d. In particular a tail made of multiples of d>=4 cannot synchronize 1 and 3. The converse is false: the strictly positive constant tail (2,2,…) has even gcd two, but its drivers (2,0,0,…) never synchronize all heights at cap eight. These are actual-fold obstructions, not conclusions from the absence of any fixed modular prime run. The classical setting is [Odlyzko's consecutive-prime difference problem](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/).
