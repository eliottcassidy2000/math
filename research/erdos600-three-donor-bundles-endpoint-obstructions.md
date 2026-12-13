# Erdős #600: exact endpoint obstruction for the three-donor bundle

The [one-shore degree-two reduction](https://github.com/eliottcassidy2000/each-problem/commit/57d06cbea64d0a0111cad8d6bc639a3292ff390e) leaves isolated parallel bundles, and its pair-level rule assigns zero gain to a component with three donors and two recipients. We use the [actual endpoint matching rule](https://github.com/eliottcassidy2000/math/blob/6106a32c832299bf3708eb19d177033bf10524ef/research/erdos600-two-link-paid-graft-hall-expansion.md). The atlas distinction is [guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): carry the endpoint slots, not just the occupied row. Gains below are before the single central cost of three.

Write A_1,A_2 for recipient pairs and B_1,B_2,B_3 for donor pairs. The six occupied panels are each one of four single contacts or two full matchings.

## Exact tests

- **One donor, no payment.** Its two panels must both be single contacts and use opposite endpoints of that donor. This gains two. Call the column split.
- **Two donors, no payment.** Both columns must be split, and in each of the two rows their single contacts must use opposite recipient endpoints. This gains four. No third donor fits into the four recipient endpoints.
- **One payment.** A positive gain requires two donors after deleting one row. This is possible exactly when two single contacts in the surviving row use opposite recipient endpoints, giving gain one. Three donors cannot use the two surviving endpoints. Two payments give at most zero.
- **Reverse.** A reverse donor has three contacts, so no unpaid move is legal. A positive move requires paying one original donor column and taking both original recipient pairs. Exactly the four panels of the remaining two columns must form a matching. This is the same four-gain test above. Reverse then gains one and cannot unlock a forward-sealed pattern.

Thus the exact sealed criterion is: **in each row all single contacts use the same recipient endpoint; no column is split**. In particular all-double panels are a genuine obstruction. There is also a fully single-contact sealed pattern: send every contact to port zero at both ends. Conversely, on the cap-one graph each nonsealed isolated bundle admits at least one unit of forward gain. Bundle gains add for the same orientation, so the number of nonsealed three-donor bundles at the selected edge is at most g+3 for gap g=F₂(n)−F₁(n). This applies in particular after the one-shore degree-two reduction, without any bound on the other shore before that reduction.

## Count and realizability

There are **8,992 sealed assignments out of 46,656** on named and endpoint-marked pairs. To count, prescribe one port to hold all singles in each row. With both chosen ports fixed, each column has 4²−2=14 choices: two singles with opposite donor port are forbidden. An all-double row can be assigned either named port even though it has no singles; remove this overcount by inclusion–exclusion. The resulting count is
`4·14³ − 4·8³ + 4³ = 8992`.
Exhaustion gives the full table (forward gain, reverse gain): (0,0): 8,992; (1,0): 12,960; (2,0): 23,072; (4,1): 1,632. For a short replay enumerate six entries from {1,2,4,8,6,9}, bits 2i+j meaning contact from recipient port i to donor port j. Evaluate the row and column tests above in descending gain order.

Every such assignment is realized by a cap-one graph: start with the central triangle and the five specified link triangles, and give every cross contact a separate private triangle tip. The only unwanted all-original triangle could contain an internal pair and a single vertex on the opposite shore, which the panel-matching condition rules out. Hence the sealed cases are not artifacts of an impossible local diagram.

**Scope:** a local obstruction and refinement of the bounded-gap structure, not a resolution of Erdős #600. A different move or a global incompatibility across central edges is still needed to discard the realized sealed panels.
