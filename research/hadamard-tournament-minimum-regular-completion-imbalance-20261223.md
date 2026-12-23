# Exact minimum regular completion of an arbitrary tournament

Circular pass 72, directory 000011. Financial/technology source methods excluded; independent tournament vertex-extension geometry.

Let T on n vertices have outdegrees d_i. Define D=max_i |2d_i-(n-1)|, its maximum absolute net score. Then the minimum number of new vertices needed to embed T as an induced subtournament of a regular tournament is exactly D. In particular an input tournament need not pay the universal worst case n−1; the precise price is the largest individual imbalance. Any larger m with n+m odd and m>=D also works.

Necessity: if m new vertices are added, each existing vertex gains between 0 and m wins, and its final required score is (n+m−1)/2. Thus d_i <=(n+m−1)/2<=d_i+m, exactly m>=|2d_i-(n-1)|. The parity of every net score is n−1 mod2, so D itself makes n+D odd.

Sufficiency: m=0 means the tournament was regular. For positive m satisfying the conditions, let x_i=(n+m−1)/2−d_i, integral between zero and m. Sum_i x_i=nm/2. Construct the binary n×m cross-arc matrix with row sums x_i, and with column sums as balanced as possible: circle the m columns; place x_1 consecutive ones starting at column zero, then x_2 starting immediately after the first row's final position, and so on. No row repeats a column since x_i<=m. The total concatenated interval of nm/2 slots distributes over the m columns with each column sum floor(n/2) or ceil(n/2). Direct old→new when the cell is one.

If column j has sum y_j, its new vertex wins n-y_j cross arcs, so needs internal outdegree
```
(m-1)/2 + y_j - n/2.
```
If n even, m odd and every column sum n/2: any regular m-tournament works, obtained by the cyclic orientation. If n odd, m even (exactly half of the columns have the larger sum); the required internal scores are m/2−1 and m/2, m/2 of each. Obtain this almost-regular tournament by deleting one vertex from a regular tournament on m+1 sites; relabel its internal scores to the required columns. This realizes the specified completion exactly. QED.

Consequences:
- transitive n-tournament has D=n−1 and optimally embeds at size 2n−1;
- almost-regular even tournament has D=1 and needs just one new vertex;
- regular odd tournament already has D=0;
- any odd input whose scores lie within 1 of half the order-minus-one needs at most two new vertices.
For n>1 the completed regular tournament is strongly connected: a nontrivial SCC cut would require all cross arcs in one direction, whereas regularity gives exactly equal total outward and inward across every cut. Thus the construction repairs both individual net scores and strong connectivity, without deleting or flipping an original arc. This is not a claim about Hamilton-path counts or preserving converse symmetries of the input.

Archive roots: marked two-shore count supply (endpoint cross register), balanced Collatz packets (same multiplier different carried translation), fixed lifts and generator blind bit (joint compatibility rather than individual lift). The earlier modular score universality theorem controlled target residues; this one gives a sharp size budget to upgrade an arbitrary existing board WITHOUT changing its physical internal arcs. No financial or cryptographic technology analysis.
