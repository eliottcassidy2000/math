# Collatz parity capacity of a fixed prime quotient

**2026-12-01.** Sharp one-child bound, a length-only obstruction even with multiple children, and a structural two-child construction reaching every odd parity word. These concern prescribed **residues** of tournament Hamiltonian counts, not prescribed absolute integers.

## 1. One transitive child loses three quarters of the words

Let \(H(k)\) be the count after replacing one vertex \(v\) of a fixed tournament \(Q\) by a transitive \(k\)-chain. Compress maximal runs in the chain to copies of \(v\), and let \(c_r\) count the resulting directed words with \(r\) copies of \(v\). A word contributes \(r!\,S(k,r)\), the number of surjections of chain vertices to its ordered nonempty runs. Each assignment has a unique increasing order within each run. Consequently
\[
 H(k)=\sum_{j\ge1} a_j j^k,\qquad
 a_j=\sum_{r\ge j}(-1)^{r-j}\binom rj c_r\quad(k\ge1).
\]
Permuting the \(r-1\) return blocks between occurrences of \(v\) is free, because all other vertex labels occur just once, and these blocks are disjoint and nonempty. Thus \((r-1)!\mid c_r\) and \((j-1)!\mid a_j\). In particular all odd bases \(j\ge3\) have even coefficient.

For a modulus \(2^m\), \(m\ge4\), and \(k\ge m\), all the even-base terms vanish. The exponent of the odd units modulo \(2^{m-1}\) is \(2^{m-3}\), so the remaining terms are periodic modulo \(2^m\) with period dividing \(2^{m-3}\). The [Bernstein–Lagarias parity correspondence](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) identifies parity words for \(m\) steps of the divided Collatz map with starting residues modulo \(2^m\). Thus at most a quarter of the \(2^{m-1}\) odd-start words occur in this tail.

This is sharp on the prime five-vertex board \((20,1,2,7,14)\), marking vertex zero. Its run coefficients are \(9,10,2\); hence \(H(k)=-5+4\cdot2^k+2\cdot3^k\). The order of \(3\) modulo \(2^{m-1}\) is exactly \(2^{m-3}\): squaring successive powers gives \(v_2(3^{2^t}-1)=t+2\) for \(t\ge1\), with the \(t=0\) case immediate. Thus the image in the tail is exactly the residues \(1,13\bmod16\) inside the residues modulo \(2^m\). The remaining exceptional initial lengths can add at most \(m-1\) words.

The highest exponential base is the maximum word run count. By the [matching guard](../presentation_to_path_matching_guard_20261130/README.md), it equals one plus the largest matching of arrows from the out-neighbors of \(v\) to its in-neighbors. Each return block needs such an arrow, and matching arrows can be assembled into disjoint return blocks; unused vertices insert in the resulting directed word by the tournament insertion lemma. If the matching has size at most one, only bases \(1,2\) remain, so the tail selects just one parity word at each depth.

## 2. More lengths alone still cannot select both odd classes mod four

At modulus four the same one-mark formula is constant for \(k\ge2\), since the even bases vanish and every nonconstant odd base has an even coefficient. To extend this to any number of independently expanded children, vary **one** child at a time and regard every other child as already expanded into individual labeled vertices. The single-mark argument then applies literally. There is no need to assume that permuting repeated return blocks is free when several labels repeat in a single skeleton. This shows that length-only transitive substitutions with all widths at least two cannot access both second parity bits. Likewise at modulus eight, holding the parity of each width fixed is enough to hold the readout fixed for widths at least three.

## 3. Structural changes in two children recover all words

Fix any tournament \(Q\) with two marked vertices (the prime five-vertex example works). Keep all block sizes fixed. At the first mark use a chain of length \(K\ge3\), optionally replacing three consecutive chain sites by a directed triangle (\(b=0,1\)). At the second mark use \(t\) ordered copies of the strong four-vertex tournament, followed by singleton padding to width \(L\). The latter keeps it an ordered join and changes exactly the internal structure, not the quotient or its block sizes.

The optional path-slot polynomials of a triangle and the strong four-vertex tournament are \(q^3+2q\) and \(q^4+4q^2\), respectively. These follow by evaluating the [Grinberg–Stanley cycle-pack formula](https://arxiv.org/abs/2307.05569) on \(q\) equal variables: the triangle has one directed triangle, the strong four-vertex tournament two, and neither has other odd cycles. Alternatively the formulas are direct small path-cover checks. Optional slot polynomials multiply under ordered join, since each slot is occupied by the concatenation of its paths in the components. Thus the two payload polynomials are
\[
 q^K(1+2/q^2)^b,\qquad q^L(1+4/q^2)^t.
\]
Here expressions with a formal negative power are shorthand for ordinary polynomials after multiplication.

The exterior count is separately linear in the two slot polynomials: every compressed path word reads a product of their nonempty slot counts, which are themselves linear combinations of optional evaluations by inclusion–exclusion. When a monomial \(q^a\) occurs, it is exactly the profile of a transitive \(a\)-chain. In particular every evaluation where both inputs are actual nonempty payloads returns an odd Hamiltonian count.

Fix a depth \(m\ge2\), set \(L=2^m\), and permit \(0\le t<2^{m-2}\). All payloads exist, with at least four padding sites even at the largest \(t\). Write \(F(b,t)\) for the count. Flipping \(b\) changes \(F\) by twice an odd count (the first payload becomes a chain of width \(K-2\) in the difference), hence changes the class modulo four. The value of \(t\) cannot change that class. For two allowed values separated by \(2^s\), expand
\[
 (1+4/q^2)^{2^s}-1
     = 2^{s+2}q^{-2}+\sum_{j\ge2}\binom{2^s}{j}4^j q^{-2j}.
\]
Every coefficient in the sum is divisible by \(2^{s+3}\), using \(v_2\binom{2^s}{j}\ge s-v_2(j)\). The first term shortens the current second payload's singleton tail by two, so its exterior count is odd. It follows that
\[
 F(b,t+2^s)-F(b,t)\equiv2^{s+2}\pmod{2^{s+3}}.
\]
From one \(t\) to another, factor their distance as an odd multiple of \(2^s\) and sum these congruences. Thus \(t\) bijects with the \(2^{m-2}\) residues in its one class modulo four. Together \(b,t\) cover every odd residue modulo \(2^m\) **exactly once**. To prescribe a word, first choose \(b\) modulo four, then lift one bit at a time by choosing whether to add \(2^s\) to \(t\); adding it flips the next unresolved bit without disturbing any earlier bits. This is a constructive inverse for the parity word, on a fixed number of vertices for each \(m\).

The contrast is precise: changing only chain lengths cannot choose even the second parity bit across both odd classes on a fixed quotient. Changing internal structure can choose all the bits without changing the exterior quotient. The construction uses a block of length \(2^m\), and it does not bound the gap to a prescribed absolute target or give a Chan–Pak proof.

Run `node replay.js` for the literal sharp board, two-child substitution checks, and exact modular certificates through depth eight. Compare the [earlier reversible unary branch code](../prime_quotient_collatz_branch_code_20261201/README.md), which encodes the construction history in a polynomial rather than selecting actual parity words.
