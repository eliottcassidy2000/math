# Strict fifth-moment padding for 2|3|3|2 at minimum active support

Continuing the [strict degree-five table](https://github.com/eliottcassidy2000/math/commit/eddbaa5432a76a9dd49da1320cb98b62e5a33ee7), use
```
A = (-20,-16) / (-13,-11,-3) / (3,11,13) / (16,20)
B = (-19,-17) / (-15,-8,-4) / (4,8,15) / (17,19)
```
The two moment vectors through degree five are both (0,1910,0,537638,0), while sixth moments differ by 9,072,000. The four block sums are (-36,-27,27,36). The joint gaps are 1,6,1. The signed prefix walk is (-1,0,2,-1,0,-1,2,0,-1,0), so the listed seams are exactly the internal equal cuts. The six remaining internal indices include the three displayed equal cuts only if one counts all nine internal indices: there are exactly six nonzero entries at positions 1,3,4,6,7,9.

Construction: centered triples (-6,2,4) and (-5,-1,6) have second-moment difference -6 and third-moment difference -234. Shift them by 9 and put their reflections below zero. Balance with radii 2 and 1 on the two sides of a duad centered at 18, plus reflection. Reflection kills the odd moments; one quadratic equation in the two centers balances the even fourth moment. The separation of the two joint hulls is strict. Dilation allows unlimited distinct common singleton padding, and translation makes every entry positive.

For strict active profiles with these fixed block lengths the active support is necessarily 10. Grouping whole adjacent blocks also gives degree-five equal readings with fewer prescribed seams at the same support. This witness has six, not five, disagreeing cuts and is not an optimal witness for the general mixed-distance problem.
