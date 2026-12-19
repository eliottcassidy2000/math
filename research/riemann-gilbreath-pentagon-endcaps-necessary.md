# The two endcaps are necessary for a five-source winner pentagon

The [raised-endcap construction](https://github.com/eliottcassidy2000/math/blob/e955d8b01b601152b8056f6f596439ccb6e20ef8/research/riemann-gilbreath-winner-graphs-realize-every-cycle.md) gives chordless cycles, and [Sun's pair of endcaps](https://github.com/eliottcassidy2000/abstract-structures/blob/a1d88752c035ffa9bb937ce10eefde8a8ece5842/concepts/local-update-global-read/gilbreath-cycle-endcaps-sharp-span.md) attains a prime span of 36. In the five-source case the endcap form is actually **necessary**, so 36 is sharp among *all* five-gap consecutive odd-prime tapes with loopless winner graph C₅, not merely within that construction.

Start with a positive tape (a,b,c,d,e). Its initial comparisons give the path 0–1–2–3–4. To be exactly C₅, the remaining edge must be 0–4. Hence both endpoint names must persist until they meet: in particular a>b and e>d, and later each endpoint can propagate only through the corresponding boundary. The first difference row has positive boundary entries named 0 and 4 and two middle entries.
- If the left middle entry is positive, it must have name 1; name 2 would give chord 0–2.
- If the right middle entry is positive, it must have name 3, or there would be chord 2–4.
- Both cannot be positive: that gives chord 1–3.
- If only the left middle entry is positive, the next row has names 0,1,4: the endpoint must win on the left, the middle positive beats zero, and the right endpoint wins against zero. That gives chord 1–4. The reflection excludes only the right being positive.

Therefore both middle differences vanish: b=c=d, with strict raises at both ends. Sufficiency is the original two-endcap argument.

For six consecutive odd primes, write the half-gaps as (b+u,b,b,b,b+v), u,v≥1. The four interior primes are an arithmetic progression and all exceed 3, so 3 divides b. A span less than 36 forces b=3 and u=v=1. Its offsets are (0,8,14,20,26,34) and cover all residues mod 3. The only possible odd-prime start not immediately ruled out is 3 itself, where 5 and 7 are interlopers. At span 36, only the two orientations of u,v=1,2 remain; the verified consecutive primes 6301,6311,6317,6323,6329,6337 realize one. This does not assert a minimum span for larger tapes whose winner graph merely *contains* an induced pentagon.
