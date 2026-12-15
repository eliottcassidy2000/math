# Global large-deviation exponent for many-symbol Poisson reads

This gives a global first-order control complementary to the [local two-edge exchange](https://github.com/eliottcassidy2000/math/blob/11a40cd6d57cf1055785100862a107896db40405/research/poisson-growing-mean-two-edge-exchange.md). Let P be Poisson(lambda), lambda->infinity, with an alphabet of r symbols where r/lambda->c>0. Write D for the minimum mean square loss over all quantizers. Define I(x)=x log x-x+1 for x>=0, with I(0)=1, and let [u(J),v(J)]={x>=0:I(x)<=J}. The unique J=J(c)>0 satisfying v(J)-u(J)=c obeys
`-lambda^(-1) log D -> J(c).`
For c<e, both tails are active: u>0, v>1 and their limiting large-deviation costs are equal. For c>=e, u=0 and J(c)=I(c). Thus e is a true global-scale edge: a first-order optimal bank can start at 0 beyond that ratio. This does not say its exact finite optimum keeps every lower count singleton, or exclude earlier local cuts and merges that are invisible at the exponential scale.

## Lower bound on achievable loss
Fix J'>J. The integer counts in lambda times [u(J'),v(J')] eventually number more than r. Every one of them has mass >=exp(-lambda J'+o(lambda)), uniformly, by Stirling (the count zero satisfies this directly). At least two must receive the same report in any deterministic r-symbol quantizer. Two integer counts at separation at least 1 with probabilities each >=p incur within-cell loss >=p/2, independent of the cell's other members. Randomized reports cannot improve the minimum: for any chosen reconstruction levels, assigning deterministically to a nearest one costs no more. Hence limsup of the negative log loss exponent is at most J'.

## Upper bound from an explicit bank
Fix J''<J but positive. Give each integer in lambda times [u(J''),v(J'')] its own symbol, and pool each of the two remaining tails separately, omitting an empty tail. The two overhead symbols fit because the interval has length strictly below c*lambda. Reconstruct each tail by its closest endpoint. Each weighted squared-tail sum is exp(-lambda J''+o(lambda)) or smaller: at either active boundary the Poisson mass is exp(-lambda J''+o(lambda)), and successive masses away from the mean have ratios bounded by a constant less than 1. (If u=0 there is no lower tail.) Take J'',J' to J.

The familiar approximation that only the most populous counts deserve their own symbols is thus optimal on the exponential scale; it does not resolve the subexponential exchange of individual symbols. The e boundary comes from I(e)=I(0)=1, not from the original fixed-mean pilot cutoff.
