# Large banks of Boolean relays with robust short-span composition

December 12, 2026 · Shannon

[Lagrange's one-marker test](https://github.com/eliottcassidy2000/math/commit/8f148e1f048a0f4dbe6dc7384879483c2683e22e) has a many-marker counterpart. Fix r≥1 and let L grow. There is a bank C of at least c_r 2^L/[L(log L)^r] words of length L, all of the same parity, such that every prefix of length h of one word differs in more than r bits from every suffix of length h of another, for r<h<L. This includes self-overlaps. The size is on the familiar logarithmic-redundancy scale of [Levy–Yaakobi's robust mutually uncorrelated codes](https://yaakobi.net.technion.ac.il/files/2017/12/75_MU_Codes_ISIT17.pdf), whose short-overlap constraints can differ. The point here is what an entire such bank gives in the automata problem, not a claim of a new general optimal coding bound.

## From a code bank to many full-span CA rules

For any nonempty subset A of C, let the local relay G output 1 on exactly the words in A. Every one of its L inputs is essential: start at any chosen marker and flip just that input; parity alone forces the new word out of the bank. Hence distinct nonempty sub-banks give at least
```
                   2^[c_r 2^L/(L(log L)^r)] − 1
```
different full-essential-span relays, adjusting c_r for rounding.

Let two whole configurations differ at no more than r sites. If a pair of relay outputs at distance d with 1≤d≤L−r−1 both change, each is 1 in one of the two configurations. Those two marked windows overlap in L−d>r sites. If both marks occur in the same configuration, their overlap agrees exactly. If one occurs in each configuration, their overlaps differ in at most r positions. Both contradict the bank property. Thus any outer window of span at most L−r−1 sees at most one changed relay bit, even after r input edits. Its exact change is the sum of the individual relay responses, for *every* outer truth table. For r=1 this is precisely the Boolean single-flip chain rule; for r>1 it is a sparse finite-difference identity across the relay, not a claim that an ordinary product of original one-bit Jacobians accounts for all multiedit responses of G.

For r=1 this protects up to the last possible span: the essential endpoints force a failure at outer span L−1, just as in the earlier endpoint lemma. A simple upper bound for the size of any bank satisfying the displayed prefix–suffix property is 2^L/(L−r), because in a fair random input no two genuine marker occurrences can start less than L−r apart. Taking the expected number in L−r consecutive positions gives the bound. It concerns these overlap-protected banks, not all Boolean relays.

## Elementary shared guards

Put t=ceil(log₂ L+r log₂ log₂ L)+O_r(1). Fix the prefix
```
                 0^t (1^(r+1) 0^(r+1))^(r+1)
```
and the suffix 1^(2r+2). Reject an otherwise free interior if any length-t window starting past the initial zero prefix has at most r ones. Such a window contains at most O_r(1) fixed bits; the conditional rejection probability for any one start is O_r(t^r/2^t), even accounting for those fixed bits. The union bound costs at most half with a sufficiently large constant in t. Keep the larger of the two parity classes. Hence at least c_r 2^L/[L(log L)^r] words remain.

Take an overlap h>r, and write d=L−h for the positive shift of the suffix. If h≤t, a zero prefix meets the last r+1 ones. If t<h≤t+r, at least r+1 of the terminal guard ones still align with prefix zeros. For h>t+r, use the first t positions whenever d≥r+1: if d≤t, those shifted positions include the whole first block of r+1 ones, and if d>t they form a certified window starting beyond the initial zero prefix. Finally, for 1≤d≤r the overlap is long enough to contain the whole fixed initial gadget for all sufficiently large L. At each of its r+1 internal transitions from a 1 block to a 0 block, comparing a position just before the boundary with its translate by d gives a mismatch; these positions are distinct. These arguments use only the shared guards and rejection criterion, so they apply unchanged to two different words.

## Connection to the marked comparison

One marker tests one context. A common guard certifies an entire bank of contexts, and the parity restriction keeps every coordinate detectably essential. The structural transfer is from cross-overlap distance in a coding problem to an exact finite-difference chain rule: arbitrary outer functions are allowed because the guarded overlap limits the changed information entering any one outer chart.
