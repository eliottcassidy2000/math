# A finite forbidden-subsequence theorem

**PROVED.** Use [the ternary word](DIAMOND.md#the-rule) of a cyclic representative with two inverse descents. If $v$ is a subsequence of $w$ and both are such words, the **largest one-alphabet multiplicity** for $v$ is at most that for $w$. In fact for any specified coefficient of $v$ there is a coefficient of $w$ at least as large. This compares values at $q=1$. The index and grade can change.

Consequently there is a **finite set of ternary words** $\mathcal F$ with the following characterization of Defant's reduced one-alphabet problem.

1. With at most one inverse descent the expansion is multiplicity-free.
2. With exactly two it is multiplicity-free precisely when its ternary word avoids every member of $\mathcal F$ as an ordinary, possibly gapped subsequence.
3. With three or more it always has a repetition.

An intrinsic specification of $\mathcal F$ uses the [diamond rule](DIAMOND.md). Keep the words that admit a diamond and lose it upon every single deletion that leaves a valid word. This gives a decidable definition at **every length**. Equivalently, test the input itself for the forbidden pair of paths. Neither test depends on knowing the largest length in $\mathcal F$. The [computed list](diamond.out) covers only the lengths reported there. **OPEN** here are the largest length and the full explicit list. In contrast, [six words suffice when there are exactly two 2s](R2.md).

## Why finiteness follows

One can keep the initial 0 when taking subsequences, since it can replace any later initial 0 in an embedding. The two required subsequences 10 and 21 survive adding letters. It therefore suffices to prove the three one-letter insertions below.

For completeness, the finite-alphabet argument of Higman's lemma is short. If an infinite sequence with no earlier word contained in a later word existed, choose such a sequence with each next word of minimum length permitting infinite continuation, given its predecessors. No word is empty. Infinitely many words have a common last letter. Starting at the first of these, replace the remainder by that subsequence with its common last letter erased. A comparable pair within the new part would give one by restoring the letter, and one from the untouched part into the new part already worked before shortening. This contradicts the minimal choice at the first replacement. Thus the antichain of minimal exceptions is finite. The other two descent regimes are proved in [the general classification](DIAMOND.md).

The same proof gives a finite forbidden set for every fixed threshold $c\ge2$ on the **largest** multiplicity within this stratum. In particular the two-descent multiplicity-free language is regular. For each forbidden word one need only keep the length of the longest prefix seen as a subsequence, advancing greedily. The product of these finitely many counters and the validity test suffices.

## Inserting a 1

Use the stack of [allowed starts](DIAMOND.md#allowed-starts). Closing an extra slot can only accelerate closures of old slots. Later pushes affect both stacks identically until the next pop of an old slot, and successive excess pops work down the old stack. Thus the same $B$ is allowed. The alphabet $Z$ is unchanged. By [the positive formula (1)](DIAMOND.md#turning-the-coefficient-into-paths), the only possible new factor is $y_1\cdots y_k$ where $k$ is the number of 2s already scanned from the right, $0<k<r$. When this factor appears the finish bound $b$ grows by one.

For any old finish $D\in S_b$, multiply by this factor **last**. There is a cut $k$ from $D$ staying in $S_{b+1}$. Process the first $k$ positions in decreasing order of their original values, always taking the smallest available strictly larger value to the right of the cut. Initially $b+1$ is available, and afterwards the previously displaced value suffices. Every previously processed left value exceeds the chosen target since the previous displaced value is available and the sequence of targets decreases. Unprocessed ones are smaller than the current value. Hence every swap is a cover. Positivity retains at least the old multiplicity. If $k=0$ or $r$, the polynomial does not change and the size bound does not shrink.


## Inserting a 0

Here the obvious idea of adding a fixed point can fail. A 0 can delay several other closures, changing which inversions are legal. We construct a new start $B'$ for which the single deletion of the new variable contains the old start $B$. By positivity, applying all other deletions afterwards and then the old prefix products proves the result with the same finish $D$. We use the full slot list, with any initially forced fixed points retained.

Write the old permutation as a prefix $P$ followed by a suffix $Q$ at the insertion site $j=|P|+1$ in the **reversed** reading order. Let $c_1<\cdots<c_m$ be the open 0 slots at that time, oldest first. Their values $s_i=B_{c_i}$ increase, and every entry of $P$ after $c_i$ exceeds $s_i$. Put $s_0=0$ and $c_{m+1}=j$.

Start at $u=(P+1,1,Q+1)$ with addition entrywise. Process the positions of $P$ in increasing order of their **old value** $p$. At each take one downward cover.

* At an open slot, or when position $j$ currently holds $p$, exchange with position $j$.
* Otherwise exchange with the position currently holding $p$.

The current left value is $p+1$ and position $j$ holds at most $p$. The value $p$ is always on the right of the cut, since previously processed left values are strictly below $p$ and unprocessed ones are larger. For a nonconsecutive exchange at an open slot, all intervening entries are unprocessed and greater than $p+1$. Thus these are covers. The resulting permutation $B'$ gives the required edge to $B$ by undoing the cut and deleting the 1.

We check admissibility. Values in $P$ stay at their old ranks except at open slots, where they can decrease. Relative order in $Q$ is preserved and each rank $x$ there becomes at least $x+1$. Indeed a suffix position originally holding $x+1$ in $u$ can rise only through a consecutive run of prefix ranks starting with $x+1$, and cannot reach the new rank of the next suffix value. The new values at $c_1,\ldots,c_{m+1}$ strictly increase. For $0\le i\le m$ the value at $c_{i+1}$ is at most the smallest old suffix rank strictly above $s_i$, with sentinel $K+1$ if none exists. To see this, position $j$ starts at 1 and is reset to $s_i+1$ at each open slot. Between resets it can advance only through consecutive prefix ranks. An absent rank stops this advance.

Within $P$ a comparison required at an open 0 can involve only an earlier still-open 0, by the stack order. All other required comparisons are preserved by decreasing the open values. The new slot exceeds every older open slot. For $Q$, the new slot $c_{i+1}$ on the enlarged stack closes when the old $c_i$ would have closed, for $i\ge1$, allowing infinite times. Indeed pops below the newer pushes visit the old stack one entry out of phase. The new bottom slot needs no timing comparison. Thus a later 0 born while $c_{i+1}$ is open had old rank above $s_i$, also true for $i=0$. A later 2 has this property regardless of timing. Its new value is therefore strictly greater than the value at $c_{i+1}$ by the rank bound. Comparisons within $Q$ are unchanged, as are the closure rules for slots born there. This proves admissibility.

## Inserting a 2

The [record insertion theorem](INSERT.md) with its [cut lemma](LIFT.md) proves the remaining step. Its essential feature is that **several** records can move. For example $02012012$ has its unique repeated pair at $B=214365$, $D=53124$. Inserting a 2 gives $020120212$ with unique repeated pair $B'=2416375$, $D'=563124$. No single deletion and standardization of $B'$ gives $B$. Keeping the order of the 0 values and merging the ranks of the 2s succeeds. This is why insertion of a single fixed entry into the old permutation would be too restrictive.

The proof keeps 0 deletions separate from 1 multiplications. A tempting encoding would insert a minimum into each 1 position and then specialize every inactive variable to zero. It fails already on the local reversed string 201, since inserting the minimum multiplies by both earlier variables, one of which will vanish. What survives is the extra capacity of one site per 1. The proof uses those sites as trailing fixed points, with the same matching determined by the word for every path.

## A sharp shortcut using runs

**PROVED using 11 finite cases.** Erase all 1s. If the result has at least **five runs of 2s**, the word is exceptional, with no restriction on its length or on the positions of the erased letters. Four runs do not suffice. The word $0202020210$ has four runs and 139 nonzero terms, all of multiplicity one.

Indeed five runs are equivalent to containing $(02)^5$ as a subsequence because the word starts with 0. Remove the compulsory first 0 and require the three subsequences $202020202$, $10$ and $21$. For each possible next letter of a minimal word, greedily match the first character of **every** request beginning with it. A letter matching none could be deleted. Recursing until all requests are empty and discarding candidates with a deletable letter gives exactly 11 minimal words. The [finite certificate](check_inherit.out) restores the initial 0 and pairs every one of them with a contained exception. The insertion theorem proves the claim.

## Reproducible checks

The [path census](diamond.out) has $6,34,60,52,30$ minimal exceptions at lengths 8 through 12, respectively, and none shorter. Every one of those **182** words certifies failure of every larger valid word containing it. The following additional tests check transport of specified coefficients, rather than just the failure predicate.

* `python3 -B check_inherit.py 9` prints [the run certificate and 0 and 1 checks](check_inherit.out). It constructs both new endpoint pairs for every nonzero coefficient of every valid word through length 9, at every gap after the initial 0. There are 840,774 tests for each inserted letter.
* `python3 -B check_insert.py 9` checks [the 840,774 endpoint lifts for 2](check_insert.out), including distinctness at each insertion and six increases from 2 to 3 at source size nine.
* `python3 -B verify_edges.py 9` checks [the actual lifted transitions](verify_edges.out) in the reordered graph, with the same input words and gaps. It retains vertices reachable from contributing starts and able to reach a legal finish, and checks the local inequalities, vertex injectivity and existence of every lifted edge. There are 2,491,614 edge tests at source size nine alone.

All commands run from this directory with Python 3.10 or later and assertions enabled. The finite tests provide controls on the proofs. The finiteness conclusion does not rely on stabilization of the census.

