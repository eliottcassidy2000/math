# Exact Mersenne Hamilton counts from one apex

The [buffered one-apex compiler](https://github.com/eliottcassidy2000/math/blob/5a7117bd78abd346beced041b3fbf7c1e8b825c9/research/chan-pak-one-apex-all-modulus-buffered-bit-compiler.md) gives modular coverage but leaves height uncontrolled. Here is a height-controlled exact family, using the same inversion count:
```
H(1 0^(m−2) 11 0^(m−1)) = 2^(2m−1)−1       (m≥3)
H(1 0^(m−2) 101 0^(m−1)) = 2^(2m)−1       (m≥3).
```
Thus every Mersenne value 2^k−1 with k≥4 is attained, with chain width k+1 and total tournament order k+2. The k=4 case is the separate word 10010. The value 7 (k=3) is not represented in this family, consistent with the Chan–Pak gap. These are exact values, not just residue classes.

For a verification, index the chain starting at 0. Write Q=(H−1)/2. For even chain length n=2m use ones at positions 0,m−1,m. Start with only the one at 0, giving Q_0=2^(n−2). Turning on position i>1 changes this baseline by 2^(n−i−2)−2^(i−2), because it adds the inversions with later zeros and removes the old inversion from position 0. When two positions i<j are turned on, also subtract their mutual inversion weight 2^max(0,j−i−2), counted by the linear change at i. For i=m−1,j=m the two linear changes cancel and the interaction is one. Thus Q=2^(n−2)−1. When n=2m+1 use ones at 0,m−1,m+1; once again the linear changes cancel and the interaction is one. Hence H=2^(n−1)−1 in both cases. For m=2 the adjacent baseline interactions have special weights, so the first displayed general formula starts at m=3.

The same computation gives an exact controlled neighborhood: for any chain length n with endpoint bits 1 and 0, put two additional ones at i,j with 2≤i<j≤n−2 and i+j=n−1. Then
```
H = 2^(n−1)+1−2^(1+max(0,j−i−2)).
```
The two compensating linear terms cancel, leaving exactly the interaction of the marked pair. Sliding the two marks symmetrically changes the deficit in powers of four once they are far enough apart. This is an exact arithmetic mirror construction, not an assertion that all nearby odd values occur.
