# Odd components give the next eleven erasure rungs

Extend the [two/three-erasure lane proof](./gilbreath-inverse-pascal-two-three-adaptive-erasures.md). In the complete 2τ-site lane, every site enters the target parity, reads do not repeat, and faults are flagged erasures. For τ≥12, the exact extra successful reads (above τ), in addition to the e erased reads, are

    e=0: 0
    e=1,2: 1
    e=3,...,8: 2
    e=9,...,14: 3.

At address 127 this gives 74 reads for eight erasures and 76 for nine. The boundaries 1,3,9,15 come from the maximum products of two odd component sizes, not from a prime pattern.

## General lower bound

A successful read is productive iff it merges two odd components. Every correct branch needs τ productive successes. A component of size 2s+1 needs at least s nonproductive successes inside it: it started with 2s+1 singleton odd components and finished with one, so exactly s of the at least 2s successful reads inside it were productive. Thus after w nonproductive successes the final two odd components have sizes a,b odd with a+b<=2w+2. In particular their cross menu has at most

    B(w)=(2 floor(w/2)+1)(2 ceil(w/2)+1)

edges. For e>=B(w), an adversary answers truthfully until only two odd components remain or the (w+1)-st nonproductive success occurs. In the former case it erases all comparisons between the two odd components as needed. A nonproductive success can only enlarge one odd component or leave both unchanged, so all comparisons erased this way remain cross comparisons and their count never exceeds B(w) up through w nonproductive successes. Before the (w+1)-st such success the algorithm cannot finish. When it occurs, spend all remaining erasures before giving additional truthful answers. Consequently at least τ+e+w+1 total reads are necessary. This gives the four lower ranges above and continues at larger e whenever success is possible.

## Upper bound through 14

First form pairs on remaining singletons whenever an unused comparison is available. At six or more singletons there are at least 15 edges, so no stall is possible for e<=14. When the first stage leaves exactly two singleton odd components, keep trying edges between the two odd components until one succeeds or all are erased. On a stall attach a fresh matched pair to the smaller odd component by a successful comparison, charging one nonproductive success. There are always enough untouched pairs for this attachment: even after three planned growth steps the pool provides more than 14 candidate incident comparisons, since τ>=12. The odd sizes then grow as (1,1), (3,1), (3,3), (5,3); their cross menus have sizes 1,3,9,15. At any menu larger than the global erasure budget the process succeeds with no more nonproductive read. If the original singletons' direct edge had already been erased, simply start at its exhausted menu.

The only other first-stage stall is at four singletons, with all six comparisons already erased. Attach an old matched pair to one of them, then connect that odd triple to one of the other three singletons. There are six new cross edges available across the old pair and those three singletons. If all six have already been erased (possible only for e>=12), attach another old matched pair to a *different* singleton instead. The two odd triples then have nine cross edges, four of which run between their old pairs. More directly, at the point of this second growth, the six singleton-to-singleton edges and the six initial pair-to-other-singleton edges were already erased. The four old-pair-to-old-pair comparisons alone cannot all be erased at e<=14. Join these triples productively, leaving two singleton odds and one known even component of size six. Grow one singleton via this even component (or through any sufficiently large pool of old matched pairs if needed); since at most two more failures were available, using the six-site component works, and its seven cross choices to the other singleton suffice. This costs three nonproductive successes.

Otherwise the first triple joins one singleton, giving a known even component of size four. Grow one of the remaining two singleton odds using that component when an edge survives. Query its four edges to that component if needed. If they are all erased, grow the *other* singleton using it instead (both sides exhausted would cost at least eight besides the initial six). In the boundary e=14 case both sides can be exhausted; grow either singleton via a fresh matched pair instead. Then using the other singleton and that new pair works because no more erasures remain. In the ordinary size-four growth case one gets odd sizes 5 and 1. If their five cross edges do not suffice, grow the singleton with a fresh pair, reaching sizes 5 and 3; the 15 cross comparisons suffice. The last scenario costs at most three nonproductive successes. For e<=8, the four-singleton stall leaves at most two erasures, so the size-four component is reached immediately and its four new cross edges cannot all fail; only two nonproductive successes were used.

The arguments are comparison-graph statements. They neither imply an integer bound on the unsigned difference wall nor require that actual prime drivers realize arbitrary Boolean words.
