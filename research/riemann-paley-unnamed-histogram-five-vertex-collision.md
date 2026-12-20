# The unnamed Paley histogram does not determine the induced tournament
In the square-arc Paley tournament mod 11 take A={0,±1,±2} and B={0,±1,±3}. For a support S, count N(v)=#{x in S : x−v in {1,3,4,5,9}}. In ambient order 0,...,10 the respective counts are
```
2,2,1,1,2,2,3,3,4,3,2
2,1,2,2,1,3,2,4,2,3,3
```
Both have histogram (0,2,5,3,1,0), with common induced scores (1,2,2,2,3). But the only degree-3 vertex points to the only degree-1 vertex in A (9→2, difference 4), while B reverses that edge (1→10, difference 9). Thus no isomorphism exists. This explicitly bounds [unnamed score reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/6349f53a6c9d773ab4b8d89c8fba0973de29d0b7/abstract-concepts/paley-ramp-unnamed-histogram-decodes-tournament-scores.md): all unsigned or signed moments agree, not just a finite prefix. The examples are arbitrary centered symmetric supports, not specific prime-wheel ramps.
