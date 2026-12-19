# The Rule 30 singleton can have at most one eventually periodic stationary column

In the public single-impulse orbit of Rule 30, **no two distinct fixed spatial columns can both be eventually periodic**, even with different periods and arbitrary separation. Thus if the center eventually alternates, every fixed column outside it is aperiodic, not just the masked right neighbor. In particular this gives an affirmative answer to the [question about temporal changes outside the strip](https://app.slack.com/archives/C0CR5PHT4LR/p1797688132152489?thread_ts=1797654441.791979&cid=C0CR5PHT4LR) in the sense of individual eventual periodicity, not stochastic or algebraic independence.

The [masked-neighbor theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md) supplies the adjacent-column obstruction. A finite periodically driven strip closes the gap to arbitrary separation.

## Two periodic endpoints force the interior to repeat

Let a<b be the two columns and p a common period after some time s, increased if needed so s+a≥0. The open strip has m=b−a−1 sites. Rule 30 on those sites is a deterministic finite system with fixed periodic boundary inputs. Sampling the strip every p ticks gives one fixed map on its 2^m possible rows. Its orbit is eventually periodic. Consequently columns a and a+1 are eventually periodic with a common period h; if m=0 this is just the endpoint assertion.

For completeness, two adjacent columns give every column farther left by the exact sideways inverse

    x_(i−1)(t) = x_i(t+1) XOR (x_i(t) OR x_(i+1)(t)).

So whenever columns a,a+1 are both h-periodic from s' onward, every site left of a has the same temporal period h from s' onward. This contradicts x_(-(s'+h))(s')=0 and x_(-(s'+h))(s'+h)=1, since the public singleton has occupied left edge −t in each row. No time-periodic torus has this moving edge, which is why a seven-site torus can have an alternating column without contradicting the claim.

## Explicit finite deadline

More generally, assume merely that the two endpoint traces on a finite interval [s,E] are each p-periodic there, with s≥max(0,−a), and define M=p·2^m. If E≥2s+2M+a, this is impossible.

Indeed the 2^m+1 strip samples at s,s+p,…,s+M include a repeated pair at times s' and s'+h, where h is a positive multiple of p. Periodicity on the observed interval ensures the interiors match at lag h through all times whose shifted time is ≤E. Hence the adjacent pair a,a+1 matches over that same range. To reach site −(s'+h), the sideways inverse uses d=a+s'+h leftward steps; it can do so if E≥s'+h+d. The bound follows from s'+h≤s+M, since s'+h+d=2(s'+h)+a. The two compared rows at that site are different.

Consequently an eventually alternating center does not allow any periodically driven *finite* surrounding strip, even one whose endpoints are very far from each other or have distinct candidate periods. This is a necessary condition on the public singleton orbit, and does not exclude alternation at the center itself.

Archive connection: a marked left edge distinguishes the singleton carrier from [the torus cycle model](https://github.com/eliottcassidy2000/math/blob/f0ce32248884aa4965466d1aa05552052c994eda/research/fermat-rule30-exact-temporal-torus-cycle-spectrum.md), just as two observed [Rule 90 boundary packets](https://github.com/eliottcassidy2000/math/blob/8765758448c85cbf52c79d4fe3323c4e25f7fb90/research/hadamard-rule90-two-observer-optimal-dyadic-packet-gluing.md) jointly retain information which one observer can lose. The inverse here is nonlinear; this is not a transfer of the Rule 90 read budget or of Gilbreath's moving wall.
