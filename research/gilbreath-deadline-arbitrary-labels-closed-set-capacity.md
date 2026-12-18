# Arbitrary deadline labels cannot beat contiguous labels

This extends the [fixed-prior logging minimax](https://github.com/eliottcassidy2000/math/blob/9f14828c8d9c7a12fed66799c533db8b00f15ff9/research/gilbreath-deadline-fixed-prior-compression-exact-minimax.md). Even disconnected or nonmeasurable deterministic label classes cannot improve the dense worst-prior bound. A closed-set capacity formula shows exactly what their holes cost.

Let E be any nonempty subset of the log-mass interval [0,D], K its closure, and (a_i,b_i) the open component gaps of K *inside its own hull*. With W the positive edge score of the [log-grid theorem](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md), one has

    exp(C_E) = 1 + |K|/e + Σ_i W(b_i−a_i).

Here C_E is a supremum over finitely supported input priors, and |K| is Lebesgue measure in log coordinates. The formulas in the finite channel apply regardless of whether E contains its endpoints. Every finite menu in K can be approximated by finite menus in E with convergent scores, so the two suprema are the same.

## Proof of the formula

Choose nested finite menus in K including its hull endpoints and with dense union. Any other finite menu in K can be approximated from this union; adding points increases the score, so the limit of the nested scores reaches the supremum. The singleton case is trivial; otherwise let T be the hull length. Define the missing score f(s)=s/e−W(s)≥0, and write the exponentiated finite score as

    1 + T/e − Σ_edges f(edge length).

The sum is an integral over the hull: at a point in a menu gap of length s its density is f(s)/s. This density lies between 0 and 1/e and tends to 0 as s tends to 0 since W(s)/s tends to 1/e. At every point strictly inside a component gap of K, the menu gap length converges to that component's length by density. At almost every point of K the menu gap length converges to zero: exclude the countable set of component endpoints, hull endpoints, and menu vertices, and then there are K-points arbitrarily close on both sides. Dominated convergence gives limiting missing score Σ_i f(b_i−a_i). Subtracting from 1+T/e yields the formula.

## Minimax without a contiguity requirement

Partition [0,D] into any k label classes E_b (empty classes can be discarded). For a finite prior, the conditional information loss inside each label is at most its class capacity, and the worst prior can be supported on just one class. Thus the worst loss is precisely max_b C_(E_b). Their closed sets K_b cover the interval, so Σ_b |K_b|≥D even if the classes themselves were not measurable. Some K_b has measure at least D/k; the formula gives

    max_b C_(E_b) ≥ log(1+D/(ek)).

Contiguous equal-log-width labels attain equality. If D>0 and equality holds, every closure must have measure exactly D/k, the closures overlap only on null sets, and none can have a positive-length component gap inside its hull (as W(s)>0 for s>0). Every closure is therefore a full interval; their only possible arrangement is the equal-width interval partition, up to permutation and assignment of boundary points. So there is no fractal workaround, even with a discontinuous logger.

A closed set of log measure zero can still carry positive deadline information: two distinct endpoints already have score 1+W(span), and a Cantor-like set has positive contributions from its gaps. Conversely two dense interleaved labels both retain full model capacity, even when their sets have very different measures. The closure, not the cardinality or measure of the original label class, controls this worst-prior cost.

Scope: deterministic logging with the suffix still observed, measured against the original deadline under worst finitely supported priors. Randomized loggers, output-only compression and actual Gilbreath prime-gap laws are different questions.
