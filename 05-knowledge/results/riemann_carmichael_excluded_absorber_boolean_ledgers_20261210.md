# Excluded absorbers encode exact Boolean relations in totient support ledgers

**Status: PROVED** on an allowed roster. The construction is existential and makes no complexity claim about finding its primes or about any unrestricted Carmichael fibre.

In the [simplicial support construction](riemann_carmichael_simplicial_support_ledgers_20261210.md), an allowed absorber turns a valuation capacity into an upper bound. Removing that absorber from the roster makes the same valuation a literal equality. This permits arbitrary Boolean projections and exact full cost polynomials, not just arbitrary truncated coefficients.

## Equality compiler

Given a nonnegative integral matrix A=(a_ji) and right-hand side b>=0, choose distinct odd primes q_j as constraint rows. These are **excluded** from the allowed roster. For each binary variable i choose a distinct optional prime p_i. Require v_(q_j)(p_i-1)=a_ji: if a_ji>0 impose p_i=1+q_j^a_ji mod q_j^(a_ji+1), and if a_ji=0 impose p_i=2 mod q_j. Pick optionals increasing above all rows and congruent to 2 modulo earlier optionals. Their v2(p_i-1) can be prescribed independently. All requirements are unit congruences at pairwise coprime moduli, so [Dirichlet's theorem](https://arxiv.org/abs/0808.1408) supplies the primes.

Let W consist of all odd predecessor primes of the p_i other than the constraint primes. No optional belongs to W. The allowed roster is W together with the p_i. At every row w in W set the target exponent to the whole-roster debit plus one; this forces w into every admissible support as the absorber. At each excluded row q_j set its target exponent to
`sum_(w in W) v_(q_j)(w-1) + b_j.`
At other odd rows match their fixed W debit. Optional primes demand nothing outside W and the constraint rows. Hence, once W is included, the remaining valuation tests are exactly A x=b with x_i in {0,1}, where x_i selects p_i. There is precisely one odd representative per satisfying vector, by the valuation ledger. If an optional prime is itself a target row owing to a fixed predecessor debit, its residual is zero; this creates no further test.

## Two consequences

1. **Any Boolean relation.** For a finite family of allowed patterns sigma on designated bits x_i, introduce one auxiliary bit y_sigma per pattern. Impose sum y_sigma=1 and x_i+sum_(sigma_i=0) y_sigma=1 for every i. These are 0/1 equalities. Each allowed pattern has exactly one support completion, and all other patterns have none. The empty family is encoded by an inconsistent equality.
2. **Any exact finite cost polynomial.** Given P(z) with nonnegative integer coefficients, introduce one optional per copy of each monomial z^g and impose a single equality that exactly one optional is selected. Give that optional cost 1+g. The entire roster polynomial is z^(c_W+1) P(z), not merely its truncation. The same exact polynomial can also have arbitrary exchange separation. Attach m private copies to each one-hot bit y_i, equating each copy x to y_i via x+sum_(j != i) y_j=1. Give every copy cost one. This adds exactly m to the common shift, while any two supports differ on 2(m+1) optional labels. Unlike the [multipartite construction](riemann_carmichael_arbitrary_low_grade_polynomials_20261210.md), this exact full-polynomial form deliberately exploits excluded absorbers and is not downward closed on the optional variables.

## Small arithmetic control

Take D=63 and allow only {3,29,43,113}. The 3 row forces the prime 3, while the 7 row has no absorber and requires exactly one of 29,43,113, whose odd predecessors are 7,21,7. The odd representatives are 387, 783, 3051; their totients are respectively 252, 504, 2016. The full roster polynomial is z^2+z^3+z^5.

Allowing just the excluded prime 7 already breaks this count: 441=3^2*7^2 has totient 252 and supplies another minimum-cost support. This explicitly shows why feasibility of arbitrary equalities on a roster does not transfer to unrestricted inverse totients.
