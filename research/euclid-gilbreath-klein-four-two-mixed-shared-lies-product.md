# Two mixed secants, many sites, one lie budget

Extend the [one-site exact law](https://github.com/eliottcassidy2000/math/blob/9d487ba90d772a68664a76c529f36d42000569ab/research/erdos-gilbreath-klein-four-repeated-secant-all-faults.md) to N independent Klein-four sites with both sum and difference available. A query is a local exact integer report, with repeated replies independently faultable and at most t wrong replies **across the whole product**. Arbitrary interleaving is allowed.

The sharp worst adaptive cost is **N(t+2)+t**. The sharp worst honest cost, for a protocol still protecting against t lies, is **N(t+2)**. The fixed cost is **N ceil(4(2t+1)/3)**, by the one-site distance formula and pairs differing at just one site. This is not the shared-corrupt-endpoint model.

## A local decoder priced by the lies actually spent

Each mixed secant merges a pair and labels the other two candidates separately. The two merged pairs are disjoint. With r lies still available, start with either mixed secant and **switch types whenever an answer is the merged value or is outside the alphabet**. Otherwise keep the same type. At every step stop if exactly one candidate remains within r mismatches.

To price this strategy, call the type where the true candidate is a singleton G, and the other H. Let g count true singleton answers on G; let l count G replies that trigger a switch; let h count H replies that trigger a switch. Every one of the l replies is a lie. The candidate sharing the true candidate's merged H value is refuted when g+l≥r+1, since that candidate is also a singleton on G and disagrees with both categories of counted answers. The other two candidates are refuted when g+h≥r+1: both are H singletons, hence disagree with the H switch replies as well as the true G singleton replies.

Consider the first time g+l=r+1, returning to type G first if the last answer triggered a switch. Such a return occurs because eventually replies are truthful. At that time h is l or l+1, depending on the initial type. Thus the candidate is known by then. If c lies were spent, the only truthful replies at this site were the g singleton replies on G and at most h truthful switch replies on H. Hence the total cost is at most g+h+c≤r+2+c, and the lie count c is now known exactly by comparing with the identified candidate. Stopping sooner when the remaining candidate is unique can only help.

Apply this site by site, subtracting the spent count from the remaining global budget each time. Summing r+2+c over all sites is at most N(t+2)+t, and equals N(t+2) as an upper bound on honest replies.

## Matching lower bound, including interleaving

On the first query to each site choose a truthful answer class of size at least two, then commit to one candidate of that pair. Every permitted report has such a class, so this produces an honest tape. To exclude its paired alternative (same first answer at that site) requires at least t+1 further differing reports at the site. Otherwise that alternative could explain the transcript under t lies. This gives N(t+2) even for an adaptive interleaving.

Follow that honest transcript to its final query in a protocol that stops when identification is possible. Immediately before it, an alternate full tape is still feasible. It must be at exactly t mismatches, and the last query distinguishes it from the honest tape. Replace the last reply with that alternate tape's answer. The two tapes now have remaining allowances t−1 and 0. A two-candidate game with allowances a,b needs a+b+1 further distinguishing replies (balance the discrepancies to keep both options live), so t more reads are forced. For t=0 the honest lower bound applies directly. This proves N(t+2)+t without assuming sequential queries.

The calculation is about an independently faultable reading interface on a finite wheel fiber. It does not provide a prime-adjacency certificate.
