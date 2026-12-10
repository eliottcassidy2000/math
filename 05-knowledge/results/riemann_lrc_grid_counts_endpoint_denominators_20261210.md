# Lonely-time grid counts recover endpoint denominators, not phases

**Status: PROVED** for closed rational components, including the good-time sets of integer speeds at rational thresholds. The phase-loss example is about general rational good-set models, not asserted to arise from actual LRC speeds.

The [speed-adapted endpoint decoder](riemann_lrc14_endpoint_length_factorization_20261210.md) retains the full time residues. Suppose instead that a probe returns just N(q), the number of good times on the q-grid. The complete census has an exact inversion for *endpoint denominators*, but not for point phases.

## Reflection extracts the denominator ledger

Let G be a disjoint union of closed intervals [a_i,b_i] strictly inside (0,1), allowing a_i=b_i. Write C for the number of components, mu for their total length, and L for any common denominator of the endpoints. A point component contributes two endpoint labels. Each component contributes floor(q b_i)-ceil(q a_i)+1 grid sites; at a point this is one or zero exactly as required. Thus E(q)=N(q)-q mu depends only on q mod L, with E(0 mod L)=C. In particular
`mu=(N(2L)-N(L))/L,   C=2N(L)-N(2L).`

For any positive q and q' with q'=-q mod L, the sum E(q)+E(q') is the number of endpoints whose reduced denominator divides q, with multiplicity. Indeed at a right endpoint the two floor residuals sum to 0 if q b_i is integral and -1 otherwise; at a left endpoint the two ceiling residuals sum to 0 if q a_i is integral and 1 otherwise. Add the two constant ones. Consequently, if e_d is the number of endpoint labels of reduced denominator d, then
`H(q):=E(q)+E(q')=sum_(d divides q) e_d.`
Möbius inversion, or subtraction along the divisor order, gives all e_d. The signed residual phases in E(q) and E(q') separately are not needed for this part.

For integer LRC speeds and threshold a/b in lowest terms, 0<a/b<1/2, use L=b*lcm(speeds). Every endpoint has form (bj+a)/(bv) or (bj+b-a)/(bv) at some contacting speed v. Since the numerator is coprime to b, possible reduced denominators are among b d for d dividing some speed. Given this candidate list, only two reflected grid counts per candidate are needed (plus N(L),N(2L)); no full scan of q up to L is required. This is a count-oracle statement, not a guarantee that factoring the speeds is cheap.

## Whole-census phase collision

Consider [2/5,3/5] together with either the isolated pair {1/14,13/14} or the isolated pair {3/14,11/14}. Both are reflection symmetric and have positive interval measure. Their grid censuses agree at **every** q, because either isolated pair contributes precisely 2 when 14 divides q and 0 otherwise. Their point phases are different. So even all denominator counts cannot replace the signed residue constraints in the [isolated-witness gcd clocks](riemann_lrc14_isolated_witness_gcd_clocks_20261210.md).

The direction of use is exact: equality of the whole grid census certifies equality of measure, component count and the endpoint denominator multiset, but not equality of good-time sets in this model.
