# Fixed-span endpoint folds with two wheels: exact minimum on the tails

[Erdős's fixed-span computation](https://github.com/eliottcassidy2000/math/blob/219eded1d79478fd0950e98ce77324786ffcdcde/research/erdos-gilbreath-euler-fold-fixed-span-wheel-bands.md) has an eventual 10/20 alternation in the original wheel class. The same phenomenon is an exact CRT rule for arbitrary frozen cores, including unequal left and right wheels.

Let A,B be successive absolute-value folds with nonnegative integral fold levels, whose level sums are a,b. Then A(x)=x−a and B(y)=y−b for x≥a,y≥b. On the other sides, A(x)≤a−x and B(y)≤b−y by 1-Lipschitzness and A(a)=B(b)=0. For x+y=S impose x≡r (mod m) and y≡s (mod n), with positive m,n and nonnegative integer endpoints. The affine congruence class is nonempty on the integers iff gcd(m,n) divides S−r−s. For admissible S put H=lcm(m,n), and let x₀ be any CRT solution for x modulo H. Define
```
δ(S) = dist(2x₀−S−(a−b), 2H·Z).
```

**Exact onset.** Whenever S−a−b≥δ(S), the minimum attainable apex |A(x)−B(S−x)| is exactly δ(S). In particular, S≥a+b+H suffices on every admissible wheel class. Indeed a nearest lattice point x to (S+a−b)/2 shifts by δ/2, which fits inside [a,S−b] precisely under the displayed sufficient inequality. On this tail interval the apex is |2x−S−(a−b)|, hence δ is achieved. If x<a, then y≥b and B(y)−A(x)≥S−a−b; if y<b the analogous left excess bound holds. So no earlier chamber can improve the tail value there. The argument includes zero-fold lists and the threshold equality.

**Eventual repair class.** For a desired signed difference c, a tail pair with A(x)−B(y)=c exists on infinitely many budgets iff r−s−(a−b)−c vanishes mod gcd(m,n). In that case solve y≡s mod n and y≡r−(a−b)−c mod m; it gives exactly one eventual budget class S≡2y+(a−b)+c mod 2H. Thus binary repair on the tails is the union of the classes for c=−1,0,1, with no other classes for sufficiently large S. The original wheel has m=n=30, a=204,b=74,r=s=8. Since a−b≡10 mod30, not even a binary apex is possible on the tails. The exact distance alternates between 10 and 20, recovering the source's eventual table without testing the early chambers.

Independent finite replay: enumerate lattice endpoints for 29,141 admissible budgets satisfying S−a−b≥δ, drawn from 4,000 pairs of short integer fold lists with wheel moduli from 1 through 12. Direct iteration of the folds agrees in all cases. This treats synthetic endpoint adjustments of a fixed core; it does not supply prime realizations or advance the integer wall directly.
