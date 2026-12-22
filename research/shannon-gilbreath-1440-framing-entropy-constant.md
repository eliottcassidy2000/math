# The exact entropy constant of the 1440 framing term

Extend the [optimal shared prefix weights](https://github.com/eliottcassidy2000/math/blob/ea693a9e4e750187021b010cf94955fb99a0ce32/research/shannon-gilbreath-1440-block-erasure-exact-huffman.md). Let p_a=P(A=a) for A~Bin(m,3/4), q_a=2^m(3/2)^a, and J|A=a uniform on 1,...,q_a. Let b(j) be the smallest a with j<=q_a. Then
```
P(A=b+r | J=j) is proportional to p_(b+r) (2/3)^r, r>=0.
```
Uniformly in |b-3m/4|<=2m^(2/3), the ratio p_(b+r+1)/p_(b+r)=3(m-b-r)/(b+r+1) is decreasing in r and starts at 1+O(m^(-1/3)). Thus posterior weights relative to r=0 are geometrically dominated, say by (3/4)^r for large m, and converge for each fixed r to (2/3)^r uniformly on that band. Both posterior distributions and entropies converge uniformly on the band to the geometric law (1/3)(2/3)^r, by domination (use -x log x = O(sqrt(x))).

Off the band there is probability exponentially small in m^(1/3): use binomial concentration for A and P(A-b(J)>=r)<= (2/3)^r from the prefix-weight proof. Entropy there is at most log2(m+1), so the exceptional contribution tends to zero. Hence
```
H(A|J) = log2(3) + 2 log2(3/2) + o(1).
H(J) = m(1/4+(3/4)log2(3)) + (1/2)log2(m)
       + (1/2)log2(2*pi*e*3/16) - log2(3) - 2 log2(3/2) + o(1).
```
The real-valued optimum entropy constant is about -1.915 bits. The optimum binary prefix length lies in [H(J),H(J)+1); this does not determine the Huffman rounding constant. The binomial is a uniform-word model for the phase witness, not a model of prime-window independence. The geometric leftover is a literal carry under a base-3/2 change of scale, combining the mixed-radix Ferrers address with a recognized seam rather than independently encoding its type.