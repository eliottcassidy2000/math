# An infinite rectangular spread-three family that passes both shore margins

The [named cut at (21,4,14)](https://github.com/eliottcassidy2000/math/blob/17598a569ad24ad30783d56c20aef41726db8a63/research/erdos-rectangular-omission-sharp-three-spread-flow.md) extends to every
`
(a,b,c)=(12t+9,4,8t+6),   t≥1.
`
Each host needs page spread 3. At the lower width-two band, both shores separately pass their possible-line-total checks. It is a crossed cut, not an empty intersection of the two shore bands. By [exact periodicity](https://github.com/eliottcassidy2000/math/blob/e2bfa88247d23b682f62738e0be2d358647b6e9f/research/shannon-erdos-page-spread-is-exactly-periodic.md), the obstruction also repeats on adding any number of full bc layers.

For the shared two-sided single-omission host, row quotas u_i and column quotas v_j both sum to a; page counts have row sums (c−1)(a−u_i) and column sums (b−1)(a−v_j). Their mean is 9t+45/8, so the only possible integer starts of a width-two band are 9t+4 and 9t+5. Subtract the band's lower endpoint from each page entry, leaving a board in {0,1,2}.

For the higher band, at least one row has u≥3t+3 (otherwise their sum would be at most 12t+8). Its shifted row sum is at most −t, impossible. For the lower band, the same row has shifted sum at most 7t+6. Every column's shifted sum is 11−3v, so v is 1,2,3. At least 2c−a=4t+3 columns have v=1, even if all the remaining ones have only the minimum possible other quota 2. A quota-1 column has sum eight and hence consists entirely of twos. Those full columns alone force ≥8t+6 in the named row, exceeding 7t+6 by t. There can therefore be no width-two board.

Both shore screens pass in the lower band: take row quotas 3t+2 three times and 3t+3 once (shifted sums 15t+11 and 7t+6), and take column quotas 1 and 2 equally often (shifted sums 8 and 5). All line totals are feasible separately. The [universal width-three construction](https://github.com/eliottcassidy2000/math/blob/522d391f9f3551ada26bcc2319d1eb62edc6220c/research/hadamard-erdos-rectangular-omission-universal-spread-three.md) gives the matching upper bound. This is sharp in the stipulated #600/#1033 shared host, not a solution of either general Erdős problem.
