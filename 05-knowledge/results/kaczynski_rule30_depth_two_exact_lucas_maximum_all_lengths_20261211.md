# The depth-two Lucas maximum holds at every length n>=5

2026-12-11. [Euler's depth-two result](https://app.slack.com/archives/C0CR5PHT4LR/p1796980641150939) proves the unique all-1 maximum for lengths 5–14 and n>=800. The gap can be closed. The all-1 trit word uniquely maximizes the depth-two fiber for **every n>=5**, with Lucas(n) ancestors. The finite check below needs at most ten explored nodes at any length in the nontrivial range, not 3^n words.

Use Euler's four-state row-mask matrices M_0,M_1,M_2: (3,8,0,0), (0,0,12,4), (12,2,3,1). The fiber count is the trace of their ordered product; Lucas(n) is the trace of M_1^n.

## Four consecutive ones already give a short analytic certificate

Use Euler's weights (1,1/2,1,1/phi). The weighted row norm of each letter is <=phi, and each of 0,12,222 has norm at most .956 times phi to its word length, by direct multiplication. If a mixed cyclic word of length n>=7 has a maximal run of at least four ones, rotate it to begin with the first four. The remaining product B contains a contracting block: either it has a 0, contains 12, or is pure 2 of length >=3. To check the second alternative, if a maximal initial run extends beyond four, its last 1 is followed by 2 unless a 0 already occurs. If the initial run has length exactly four, B begins and ends with 2, so any 1 in B precedes a 12 somewhere.

The active 2 by 2 block of M_1^4 is [[5,3],[3,2]]. The weighted bounds on rows 2 and 3 of B give trace(M_1^4 B)<=7 ||B||: use 3 phi<5 on row 2 and 3<2 phi on row 3. Hence the normalized trace is <=7·.956/phi^4<.977, strictly below Lucas(n)/phi^n for n>=7. This uses an even run, so the alternate eigenvalue does not enter as an error.

## The no-four-ones case: adaptive suffix upper bound

For a chosen set of allowed letters, let D_q(a,k,i) be the maximal number of paths from seam state i to terminal seam state a in q steps if the letter may be chosen *separately at each state*, with k previous consecutive ones and never four in succession. Then D_0=1[i=a], and D_(q+1) is computed by maximizing the row dot product over allowed letters. Any fixed suffix product's corresponding entry is at most D_q. For any specified prefix matrix P and its trailing run k, the full trace is therefore at most sum_(a,i) P_(a,i) D_q(a,k,i). The relaxed choices need not be reproducible by a word; they are only an upper bound.

Using all three letters, the exact table satisfies 100 D_124<=161 D_123 entrywise. Its sum of entries D_123(a,0,a) is 50747434694807102637761448, strictly below Lucas(123)=50755107359004694554823204. The operator is monotone and positively homogeneous, so the bound propagates with growth 1.61, below the successive Lucas ratios (they lie in [1.61,1.63], an invariant interval under x->1+1/x). This covers every n>=123.

For 7<=n<=122, rotate to start at 0 when any 0 is present; otherwise start at 2 and allow only 1,2. Apply the upper bound first to that prefix and, only if it does not beat Lucas(n), recurse with one more fixed letter. Every branch prunes before a counterexample; for all 116 lengths the combined number of visited nodes is at most 10 per length. The small n=5,6 direct replay yields unique all-1 maxima 11 and 18. (The short n=2,4 exceptions are all-2.)

## Exact replay pseudocode

Build D up through 124 with integer arithmetic, separately for alphabets {0,1,2} and {1,2}:

    D[0][a][k][i] = (i==a)
    D[q+1][a][k][i] =
      max over allowed x (omit x=1 if k=3) of
        sum_j M_x[i][j] D[q][a][k+1 if x=1 else 0][j]

For each n=7,...,122 run:

    visit(P=M_0,k=0,q=n-1, alphabet={0,1,2})
    visit(P=M_2,k=0,q=n-1, alphabet={1,2})

    visit(P,k,q,alphabet):
      U = sum_(a,i) P[a][i] D[q][a][k][i]
      if U < Lucas(n): return
      assert q>0
      for x in alphabet except x=1 when k=3:
        visit(P M_x, k+1 if x=1 else 0, q-1, alphabet)

This is an exact finite comparison on the trace model, not a classification of maxima at higher image depths or of Rule 30 from an individual seed.
