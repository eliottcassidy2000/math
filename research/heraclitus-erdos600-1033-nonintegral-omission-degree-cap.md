# Exact shared-host cap even when the omission degree is nonintegral

Let A,B,C have sizes a,b,c, keep B×C complete, and let every A vertex select s distinct B neighbors and h distinct C neighbors, with 1≤s≤b and 1≤h≤c. Assume only b|as; do not assume divisibility of C-neighbor masses. Then the minimum largest book is
```
max(s, h, ceil(s ceil(ah/c)/b)).
```
Every edge can belong to a triangle iff s floor(ah/c)≥b; when this holds the same construction attains the stated minimum with full coverage. It also minimizes simultaneously the maximum triangle-degree on each shore. This covers nonintegral average B×C book sizes and removes the integral omission degree restriction from [the one-page toll result](https://github.com/eliottcassidy2000/math/blob/bbf4c9d85c61506bc96d327ba2fdef51f1265b3c/research/heraclitus-erdos600-1033-multiple-omission-flat-books.md).

**Lower bounds.** The books on the A–B and A–C sides have sizes h and s. The largest number of A neighbors of any C vertex is at least ceil(ah/c). Its incident B×C books thus have total pages at least s ceil(ah/c), giving the third bound. The C vertex with fewest A neighbors has at most floor(ah/c). If s floor(ah/c)<b, it cannot cover all b B×C edges.

**Construction.** Put g=gcd(h,c), C'=c/g, H'=h/g. The C-neighbor type i consists of the h consecutive sites starting at ig in the cyclic C shore, i taken modulo C'. Give that type floor((i+1)a/C')−floor(i a/C') successive A vertices. For a fixed C site the qualifying types are a consecutive cyclic run of H' types. By telescoping the cumulative floors, the number of its A neighbors is floor(ah/c) or ceil(ah/c). Now allocate the B neighbors of each successive A vertex by giving it the next s positions of the cyclic B shore. Because as is a multiple of b the cycle remains consistent across the end of the A list. Each column's qualifying A vertices occupy one cyclic interval, so its B×C books have page counts either floor(sm/b) or ceil(sm/b) if its A-degree is m. All asserted bounds follow, including simultaneous per-shore triangle-degree maxima sh, h(as/b), and s ceil(ah/c).

For instance, a=6, b=4, c=5, s=2, h=3 gives average book 1.8 on B×C but minimum overall cap 3 due to the side books. A case where the nesting of the ceilings really costs a page is a=9,b=6,c=5,s=4,h=2: average B×C book is 2.4, maximum C A-degree is 4 and the optimal B×C cap is 3. To see an additive page beyond rounding the average, take a=6,b=12,c=5,s=10,h=2: average B×C size is 2, but some C site has at least 3 A neighbors, so its B×C cap is at least ceil(30/12)=3; the construction attains 3 on that interface. Side books are kept separate in all examples.

The theorem is restricted to the shared complete interface. Neither unrestricted Erdős problem is solved.
