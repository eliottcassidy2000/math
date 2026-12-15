# Two external lines give the next two even rank-three fixed budgets

For even q≥16 the fixed price at distance q+4 is q+7 completed labels. For even q≥32 the fixed price at distance q+5 is q+8. At the shortest phase allowance multiply by r+1; both fixed statements hold for every split of the corresponding total fault load. This extends the [four-mark external fan](https://github.com/eliottcassidy2000/math/blob/8f60d4a877f7ca5e7911402ffdfad3927202fae9/research/project11-even-rank-three-fourth-boundary-external-fan.md) and the [fourth-boundary comparison](https://github.com/eliottcassidy2000/math/blob/a4519813e77f629e6545035a6530b978fb226e58/research/project11-rank-three-fourth-fixed-and-general-fresh-finisher.md).

Take the regular hyperoval A and two distinct external lines L,M, meeting at J. There are at least two external lines: the number is q²+q+1−binom(q+2,2)=q(q−1)/2. On each of L and M keep the q positions other than J. Connect positions across the two lines when their join is also external. This bipartite graph has degree q/2−1 on each shore. Indeed a point outside A has (q+2)/2 secants and q/2 external lines through it; discard its own external line. Each remaining external line meets the opposite shore once, at a distinct position not J.

For t=2 or 3, the average number of common neighbors of a t-subset of one shore is
[
q\binom{q/2-1}{t}/\binom qt.
]
If this is strictly greater than two, some t-subset has three common neighbors. For t=2 it exceeds two at q=16 and thereafter; simplifying gives (q−2)(q−4)/(4(q−1)). For t=3 it exceeds two at q=32 and thereafter; the expression simplifies to (q−4)(q−6)/(8(q−1)). Both expressions increase on the stated ranges, as is also immediate from the original product formula. Thus we obtain respectively 2+3 and 3+3 new marks, with every joint comparison across the two chosen subsets certified external.

Every line carrying two or more new marks is external: either it is L or M, or it joins one on each shore. L and M each carry at most three new marks, and a cross line carries exactly two. All other lines retain at most two old marks and one new mark. The combined sets therefore keep the line cap of three at sizes q+7 and q+8, yielding distances q+4 and q+5. For each case a bank one smaller would require line cap two, an arc larger than q+2; counting lines through one selected mark excludes it. Singleton excludes still smaller banks. This proves the sharp fixed values in the stated ranges, not an adaptive lower bound above Singleton or a claim that the sufficient field thresholds are sharp.

The new ingredient is a complete bipartite set of external joins. Knowing the number of safe joins at each individual point would not by itself certify simultaneous choices; the common-neighbor average is what turns the degree ledger into a joint construction.
