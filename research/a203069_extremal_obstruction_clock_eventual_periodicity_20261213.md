# Fixed-width obstruction clocks have eventually periodic exact defects

This extends the [sparse/dense prime-clock constructions](https://github.com/eliottcassidy2000/math/commit/4fefc496e1e1accc6262635d241f57d7e7776644). Let S be any finite set of nonnegative integers with 0 in S, diameter L, and view S as a translate pattern on a cyclic clock of length N. Let a(N) and b(N) be the minimum and maximum sizes of a deletion-minimal translational cover of the clock by S. For A203069 use S={0,1,3,6,7,10,12,13,15,18,21}.

**Theorem.** There are exact rational slopes alpha,beta and bounded eventually periodic functions u,v, for which a(N)=alpha*N+u(N), b(N)=beta*N+v(N). This is effective using finite weighted graphs. It holds over all sufficiently large integer N, hence in particular at prime clock lengths. Alpha and beta are the minimum and maximum mean weights of directed cycles in the same local automaton. Existing patterns give alpha<=1/8 and beta>=5/18 for the A203069 core. The theorem does not identify these two slopes numerically.

## A ternary memory rather than a full two-sided window

Read start bits s_x in cyclic order. At time x determine the number of starts covering residue x using the bits at x-t for t in S. Zero is forbidden. If exactly one start covers x, mark that start as having a private residue. At time x also expire start x-L: if selected but still not marked, reject. States need keep only the previous L choices, each as one of absent, selected and still waiting, selected and already marked. A step weighs 1 if it adds a start, 0 otherwise. For N>L, closed walks of length N biject with valid cyclic start words based at a fixed named site: the finite rule reconstructs waiting/marked flags from the word, because each flag is cleared when the corresponding slot enters and then expires within L+1 steps. Each selected start having a private residue is exactly deletion minimality.

## Slopes do not depend on clock congruence

Every closed walk has mean in [alpha,beta] by decomposition into directed cycles. For the reverse comparison at *each* large N, cut any extremal periodic cycle word to length N. Only sites within distance L of the cut can be uncovered. Add starts at those uncovered sites using 0 in S. Then delete redundant starts until the cover is minimal. Away from a strip of width O(L), each old start retains the same private residue: new starts and wraparound cannot reach it, and deleting other starts cannot destroy privacy. Thus the total new start count differs from the original count by O(L) plus the fixed period remainder. This proves both extremal discrepancies are bounded, independently of N.

## The bounded remainder is actually periodic

For the minimum, write alpha=A/B with integers B>0, and replace weight w by Bw-A. Every cycle now has nonnegative total. Take shortest-path potentials from a super-source with a zero-cost edge to every state, so the reduced edge cost is a nonnegative integer; the new costs still telescope around a closed walk and total B(a(N)-alpha*N) at the optimum. For the maximum use B*beta-Bw with denominator clearing.

Given a fixed excess budget e, the lengths of walks returning to their original vertex with exact reduced cost e form a unary regular language: take the product with a budget counter 0,...,e and keep a fixed initial vertex, then unite over the finitely many possible initial vertices. Unary regular languages have ultimately periodic length sets (iterate the finite deterministic subset states on the one letter). Since the optimal excess is uniformly bounded, use only finitely many e and take the least feasible one. This proves effective eventual periodicity for both defects.

This turns the exact extreme arities into a local graph problem with a finite terminal certificate: a minimum or maximum cycle and a reduced-cost potential. It also explains the difference between checking a periodic chart in a small cyclic quotient and checking its lift: a private residue may have a unique residue-class start but two distinct integer lifts. The ternary state counts the actual local offsets separately before marking privacy.
