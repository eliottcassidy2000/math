# A Fibonacci family of arbitrary +2 substitute cores

Start with the five-old-port tournament from the four-contact construction. The fixed vertices are 0,1,3,4,8; the old port chain is 9,7,5,2,6, and the physical switch reverses 1->0. Add an arbitrary tournament U with at least one vertex, all of whose vertices beat every old port. Give one or more marked vertices of U contact type C (beat 3,8 among fixed vertices), and give all others type D (beat 0,1,3,8). No transitivity or ordering is assumed within U. Let h_C(U) count its Hamiltonian paths that start at type C.

Then the same physical arc reversal changes the Hamiltonian count by exactly
\[
2h_C(U).
\]
The five old ports may still be expanded by arbitrary positive transitive widths. In particular every tournament having exactly one Hamiltonian path from a designated root can be used as an arbitrary nontransitive +2 core; assign C only to its root. This is outside the earlier fixed-spine language.

## Why the signed reader is unchanged

Fuse the edited arc, retain the old-port run variables and enumerate the five gaps as in the previous four-contact calculation. The old-gap polynomial identity is \(2\prod x_i(1+X)(1+Y)\): a nonempty X starts in A/C and ends in C/D; a nonempty Y starts in A/B. The proof of the identity only uses the boundary test on a prefix visit, not the order of the vertices inside it. For arbitrary U substitute for each gap variable the sum of the actual induced directed paths on subsets in U, marking every vertex by a squarefree variable. The path can join an old-port subsequence because every U vertex beats every old port. Discard monomials omitting or repeating U vertices; this enforces exactly one visit overall to each physical vertex. All the cancellations hold before this substitution, so also after it. With only C/D types, Y is empty and the surviving term is exactly one spanning path in X starting at C. Every old port occurs once in that term, and transitive expansion contributes one for that run. This proves the formula.

## The strong root-unique cores are Fibonacci-many

For each n>=3, the number of rooted isomorphism classes of strong n-vertex tournaments with exactly one Hamiltonian path starting from the root is exactly \(F_{2n-4}\), with \(F_0=0,F_1=1\).

A vertex admits a spanning start path precisely when it lies in the first strong component. Here components are ordered by dominance. For an elementary proof of existence in a strong component, delete the chosen vertex v: it has an outgoing neighbor in the first component of the remainder, since otherwise that component cannot be reached from v. Now induct on the order and continue through the remaining components. Consequently, adding a new unique root to a rooted-unique suffix requires exactly one outgoing neighbor in its first component, namely the unique starting vertex of that suffix. Outgoing contacts from the new root to later components are unrestricted.

In this recursive description all strong components after the first are singletons. Indeed, before the first strong component appears the suffix is transitive. Once a strong first component exists, the new root's access to one of its vertices and incoming arcs from its others make it merge with the new root. Any later singleton pointing back into the new root swallows itself and all preceding tail vertices into this component. It merges nothing past the last such back-contact. If the suffix is entirely transitive, the last back-contact, if present, is at position at least two and creates the first strong component just as above.

Represent every rooted-unique tournament by its unique directed path order starting from the root. This is canonical; different choices of comparisons in that order give nonisomorphic rooted tournaments. Let S_n count the strong ones (S_2=0). A transitive suffix on n-1 vertices gives 2^(n-3) strong choices: the root beats the first vertex and loses to the last, with the in-between comparisons arbitrary. A strong first component of size s>=3 followed by n-1-s singletons contributes one if there is no tail, and 2^(n-s-2) otherwise, by forcing the last singleton to beat the new root and choosing the others freely. Thus
\[
S_n=2^{n-3}+S_{n-1}+\sum_{s=3}^{n-2} S_s2^{n-s-2}.
\]
Starting at S_3=1,S_4=3, subtract twice the previous recurrence to obtain S_n=3S_{n-1}-S_{n-2}; this is the even-index Fibonacci sequence.

Therefore the switch core no longer has only binary contact words, but an explicit class of about phi^(2n) rooted strong shapes, generated recursively. This counts shapes, not distinct absolute Hamiltonian counts of the enlarged boards. Exact-height coverage is a separate unsigned problem; the formula gives a wider bank where that problem can be attacked without losing the actual +2 switch.
