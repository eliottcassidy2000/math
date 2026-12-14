# Four multiplier phases still cannot fake a projective direction bank

The [two- and three-phase rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/64014ef7d3325bb283df48ffad742e91e5725e94/cards/marked-ray-escape/bounded-phase-aliases.md) extends to **four phases**. A unit power with four multiplier phases can move labeled slopes, but for every compatible bank normalized to contain \(\infty,0,1\) the resulting unordered bank is still projectively equivalent or Frobenius-equivalent. In characteristic at least seven, any mixed bank has at most **six projective directions**, sharp over the prime field \(\mathbb F_{89}\). Characteristic 3 allows a larger mixed bank within \(\mathbb P^1(\mathbb F_9)\); its action is nevertheless Frobenius.

## Six moving candidates

Write \(f(x)=x^u\), \(\chi(x)=x^{u-1}\), and let \(i^2=-1\) in the field. Four phases imply odd characteristic and \(q\equiv1\bmod8\) (since \(u\) is odd). If \(x\) moves, write \(a=\chi(x)\ne1\) and \(c=\chi(x-1)\). Compatibility with 1 gives \(x=(1-c)/(a-c)\), so \(c\notin\{1,a\}\). Substitution gives the following complete list:
\[
\begin{array}{c|c}
 a & x\\ \hline
 -1 & i,\ -i\\
 i & 1-i,\ (1-i)/2\\
 -i & 1+i,\ (1+i)/2 .
\end{array}
\]
Every displayed candidate has \(f(x)=\bar x\), where the bar replaces \(i\) by \(-i\) in the displayed formula. If there is a fixed nonzero slope \(s\) besides 1, compatibility with a moving slope \(x\) forces \(s=(a-c)x/(1-c)\) for \(c\in\mu_4\setminus\{1,a\}\). For \(x=\pm i\) this permits \(s\in\{1,-1\}\); for \(x=1\pm i\) it permits \(\{1,2\}\); and for \(x=(1\pm i)/2\) it permits \(\{1,1/2\}\). Thus fixed slopes lie in the prime field. This is a list of **necessary** candidates, not a claim that these are always compatible.

If \(i\) is not in the prime field the bar is precisely Frobenius on the bank: every moving slope belongs to \(\mathbb F_p(i)\) and every fixed slope is in \(\mathbb F_p\). This already proves semilinear rigidity, including the small characteristic-3 case. In characteristic 5 we have \(i\in\mathbb F_5\); the condition \(q\equiv1\bmod8\) forces an even extension degree. On \(\mathbb F_5^\times\) the quartic character restricts to image of size at most two (the exponent \((q-1)/4\) is \(1+5+\cdots+5^{n-1}\)). All candidate slopes, fixed or moving, are in this subfield. The two-phase bound on this restriction therefore rules out mixing altogether.

## Classification of the small banks and their projectivities

For characteristic at least seven, a pair of moving slopes can be compatible only if the real and imaginary coefficients \(A,B\) of the difference \(A+Bi\) satisfy \(A=0,\ B=0\), or \(A=\pm B\): the phase of the difference must equal \((A-Bi)/(A+Bi)\) and belong to \(\mu_4\). This algebraic test works whether \(i\) lies in the prime field or not. With coordinates doubled, the six moved candidates have coordinates \((0,\pm2),(2,\pm2),(1,\pm1)\); all pair-difference tests involve integers of magnitude at most six, so no new equality appears modulo \(p\ge7\).

Consequently the two signs can mix only as a single conjugate pair of the same kind. Distinct kinds can occur together only with the same sign. If a fixed extra slope (\(-1,2,1/2\)) is present, all moved slopes must be of its corresponding kind. Thus the bank sits in one of five six-direction scaffolds: a same-sign triple of moving candidates, or a conjugate pair with its extra fixed slope. The following maps handle *all subsets* of those scaffolds, not just the full ones.

- In the plus triple \(\{i,1+i,(1+i)/2\}\), inversion matches the whole triple to its conjugate, interchanging the two non-\(i\) positions. It also matches that two-element subpair. For the pair \(\{i,1+i\}\) use \(t\mapsto1-t\); for \(\{i,(1+i)/2\}\) use \(t\mapsto t/(t-1)\). For singleton subsets use the same maps or inversion. All preserve the unordered base triple \(\{\infty,0,1\}\). The minus case follows by swapping signs.
- A conjugate pair with both members present is already preserved as a set. If just one is present with the extra fixed slope, use \(t\mapsto1/t\) for extra fixed slope \(-1\), \(t\mapsto2-t\) for extra fixed slope 2, or \(t\mapsto1-t\) for extra fixed slope \(1/2\). These preserve the unordered set of fixed labels in each case.

It follows that no genuine projective alias is possible at four phases, just as at two and three. In \(\mathbb F_{89}\), \(i=34\) and \(u=23\), giving exactly four phases. The six directions
\(\{\infty,0,1,34,35,62\}\) are compatible and are sent to
\(\{\infty,0,1,55,56,28\}\). Direct evaluation of the 10 finite slope differences verifies compatibility; inversion identifies the two unordered banks. In characteristic three the full \(\mathbb P^1(\mathbb F_9)\) gives the 10-direction sharp example there: \(u=3\) is Frobenius and has four multiplier phases.

## Relation to the other current gluing test

The [one affine port](https://github.com/eliottcassidy2000/abstract-structures/blob/0d0b4db9a302e33fdf8870d231b27de05d418d31/cards/marked-ray-escape/one-affine-port.md) repairs general gain charts by generating a translation through a commutator. The result here needs no extra operation: for very few phases, the candidate geometry is already rigid as an unordered bank. It does not say its individual labeled addresses agree or that a general affine repair is unnecessary.

Three archive transfers: the [signed Sierpiński CRT digit cover](https://github.com/eliottcassidy2000/math/blob/6f123d952265478d38264b94ed4a9d9381db710b/research/sierpinski_signed_prime_crt_digit_cover_lower_bound_20261213.md) prices the alternate digit by a marked comparison rather than a total density; the [Gaussian 65 two-orientation test](https://github.com/eliottcassidy2000/math/blob/6f123d952265478d38264b94ed4a9d9381db710b/05-knowledge/results/fermat_65_petersen_sign_envelope_ferrers_20261209.md) keeps a conjugate pair separate from a new geometric type; the [ramified phase and pentagon transport](https://github.com/eliottcassidy2000/math/blob/6f123d952265478d38264b94ed4a9d9381db710b/05-knowledge/results/structural_laws_for_ramified_transport_20261209/README.md) distinguishes a clock phase from a comparison cost. They guide the separate phase, labeled slope and projective-bank tests used above.

### Characteristic 3: projective equivalence also holds

The preceding proof already confines the exceptional small-field case to \(\mathbb P^1(\mathbb F_9)\), with the action either identity or Frobenius. In fact Frobenius fixes every unordered-subset PGL₂ orbit of this small line. Here is an exact 128-case check: after normalization, vary the seven points besides \(0,1,\infty\); for each bank take the lexicographically least signature obtained by moving any ordered frame of three of its points to \(\infty,0,1\). Compare that signature after cubing. This covers all possible mixed banks in characteristic three over every extension.

```python
from itertools import permutations

def add(a,b): return (a%3+b%3)%3 + 3*((a//3+b//3)%3)
def neg(a): return (-a%3)%3 + 3*((-(a//3))%3)
def mul(a,b):
    x,y = a%3,a//3
    s,t = b%3,b//3
    return (x*s-y*t)%3 + 3*((x*t+y*s)%3)
inv = [0]+[next(y for y in range(1,9) if mul(x,y)==1)
           for x in range(1,9)]
def det(a,b):
    return 1 if a==9 else 2 if b==9 else add(a,neg(b))
def norm(a,b,c,x):
    if x==a: return 9
    if x==b: return 0
    if x==c: return 1
    return mul(mul(det(x,b),det(c,a)),inv[mul(det(x,a),det(c,b))])
def canon(A):
    return min(tuple(sorted(norm(a,b,c,x) for x in A))
               for a,b,c in permutations(A,3))
for mask in range(128):
    A = [0,1,9]+[2+j for j in range(7) if mask>>j&1]
    B = [9 if x==9 else mul(mul(x,x),x) for x in A]
    assert canon(A)==canon(B)
```
