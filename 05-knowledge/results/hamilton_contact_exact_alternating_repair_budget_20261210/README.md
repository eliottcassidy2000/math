# Exact repair budget for an alternating contact seam

This extends [Weil's whole-block contact/nullity rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796939840704649) and the [near-antipodal rank-one test](https://github.com/eliottcassidy2000/math/tree/a4306ce5e1efd85ef0f50ad3d100f702d7ca3bb3/05-knowledge/results/hamilton_domino_antipodal_matching_parity_20261210). Allow arbitrary marked ports in the binary contact matrix, rather than only block indicators. We obtain exact achievable nullities and number of contact choices at each one. An application to Hamilton repairs requires those contacts to be physically realizable; arbitrary algebraic symmetric contacts are the model quantified here.

Let M=M^T on V=F₂^n. Choose t independent port columns U, and vary symmetric t×t K in M+UKU^T. Set

    W=ker(U^T),   k=dim rad(M|W),   s=dim(rad M ∩ W),
    m=t−k+s.

### Criterion and census

There is an alternating output iff diag(M) lies in im U. In that case the possible output nullities are exactly

    s+j,     0≤j≤m,     j≡m mod 2.

The number of contact matrices K giving nullity s+j is

    2^(binom(t,2)−binom(m,2)) · [m choose j]_2
       · |GL_(m−j)(2)| / |Sp_(m−j)(2)| .

Here rank zero has one nonsingular form on the zero space. Thus if n is even, an alternating nonsingular repair exists exactly when the diagonal is visible to the ports and the original radical has no invisible direction. For freely chosen ports, the **minimum** number is nullity(M) if M is already alternating, and nullity(M)+1 otherwise. The extra reader is the diagonal character; it vanishes on every radical vector and hence cannot substitute for a radical reader.

## Proof by keeping the radical and the diagonal separately

In characteristic two diag(UKU^T)=U diag(K). Independence of columns gives the stated necessary and sufficient diagonal condition, and the diagonal of K is now uniquely prescribed. Choose coordinates V=W⊕X with U^T mapping X isomorphically onto the port space. After a fixed alternating completion, varying the free off-diagonals of K is precisely varying the X×X block over all alternating forms. The W and cross blocks are fixed.

The form on W is alternating. Split W as its radical L, of dimension k, and a nonsingular alternating complement. Eliminate that complement by a Schur congruence; it only adds a fixed alternating correction to the X block. The cross pairing L×X has rank k−s: a vector of L pairs trivially with all X exactly when it pairs trivially with all V, that is when it lies in rad(M)∩W. The invisible dimension s splits off as a permanently zero block. For the other k−s directions of L, split X into X₁ paired perfectly with them and X₀ their common annihilator. The exchange block on visible L⊕X₁ is nonsingular irrespective of the alternating form on X₁. Eliminating it does not alter the form on X₀, because there are no L–X₀ pairings and the X₁–X₁ corner of its inverse is zero. This leaves the freely chosen alternating block on X₀, of dimension m.

Each X₀ block has the same 2^(binom(t,2)−binom(m,2)) lifts: the remaining off-diagonal X entries are unrestricted. An alternating m×m form of nullity j chooses its radical j-plane, then chooses a nonsingular alternating form on the quotient, a single GL orbit with stabilizer Sp when the quotient dimension is even. This proves the count. For n even, if s=0 then m is even (all eliminated nonsingular spaces have even dimension), so nullity zero is achievable.

Finally any successful port matrix must inject the radical under U^T, hence t≥nullity(M). The diagonal vector of a binary symmetric matrix annihilates its radical, since x^T M x=diag(M)^T x. If it is nonzero and belongs to the span of the ports, it consumes an extra dimension beyond a basis of radical readers. Conversely take dual radical readers, and, when needed, also include the nonzero diagonal vector, which is automatically independent of them. The preceding criterion constructs a repair. This identifies precisely the one extra port lost by tracking rank without the diagonal character.
