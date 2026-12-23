# Unit-margin tournament rankings admit exact modular composition and a two-voter extension

Circular pass 67, directory 000006. Cryptographic source methods excluded. Independent tournament majority geometry continuing the seven-to-eight unit margin obstruction.

Define μ(T) as the minimum odd number of total orders whose signed pairwise margins are exactly the arc signs of T, i.e. every comparison has margin +1 in its chosen direction. Opposite-ranking pairs may always be added without changing any margin, so all larger odd counts are feasible.

**Two-order vertex extension.** For every vertex v, μ(T)<=μ(T-v)+2. Take k odd unit-margin rankings of T-v. Put the new vertex first in (k+1)/2 rankings and last in (k−1)/2, giving it provisional margin +1 against all old vertices without changing any old comparison. Let S be the old vertices that should defeat v. Add two rankings with reverse orders on all old vertices: in the first order put S before v and the complement after v; in the reverse order put v last. Thus exactly vertices in S precede v in both new rankings, decreasing their margin against v by two, while for all other new comparisons the two rankings cancel. All old comparisons cancel as well. The result gives exact unit margins.

Therefore the universal maximum M_n=max_T μ(T) obeys M_(n+1)<=M_n+2 and M_n is nondecreasing (restrict rankings to a subtournament). The preceding exhaustive theorem M_7=3 and one n8 counterexample to three rankings now imply M_8=5 EXACTLY, not merely a failure at 3. For every n>=7, M_n<=2n−11; the small seed yields a uniform linear extension budget. This is universal for unit margin; no claim to the best asymptotic majority-dimension bound.

**Exact modular composition.** Let T be formed by substituting a tournament T_i for each vertex i of an outer tournament Q, with every edge between two blocks oriented uniformly as its outer arc. Then
```
μ(T)=max( μ(Q), μ(T_1),...,μ(T_k)).
```
The lower bound follows by restricting a ranking profile to any block or one representative from each. For the upper bound take the common maximum odd K and pad every profile by opposite-ranking pairs to K voters. For each voter, order the blocks as in its ranking of Q and inside each block use that voter's ranking of T_i. All within- and between-block margins equal one. No consistency choice among independent profiles is required. Thus hierarchical tournament substitution has cost controlled by the hardest local prime core, not by the number of vertices or depth. In particular recursively substituting transitive orders and small (<=7) cores never increases the cost beyond three, no matter how many levels. Any tournament built via modular decomposition inherits exactly the maximum local unit-margin cost along that tree.

**7→8 witness consequence.** Any minimal-order obstruction to three rankings must be prime under nontrivial tournament modular decomposition: a proper outer core and every proper inner block have fewer vertices and, by minimality, each admits three. The exact modular composition would contradict obstruction. Hence the exhibited eight-site witness is a genuinely non-module, first-scale obstruction, which cannot be explained by a mere enlargement of cyclic triple modules.

Archive: cyclic ternary nodes versus core (the modules are literal commuting marks), sole short gap backward-path parity (one marked vertex can change path behavior), dark-circle cubic hub reduction (one new port adds a bounded budget). This is the exact signed ranking register, not a cryptographic construction or Chan–Pak proof.
