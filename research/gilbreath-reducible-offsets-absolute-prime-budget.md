# Reducible offsets have an absolute endpoint budget in quadratic prime blocks

For the quadratic endpoint model
```
F(j)=A+Sj+D binom(j,2)+c_j,        0<=j<=K,
```
assume D is even and nonzero, c_j belongs to a finite integer alphabet, and every F(j) is a positive prime. Call an offset c reducible if (2S−D)^2−8D(A+c) is an integer square, including zero. If there are s reducible offsets, **at most 2s indices** can use them. For an increasing progression with D>0 and S>=D/2, **at most s indices** can use them. These are absolute counts, with no asymptotic prime estimates, no edit limit, and no fixed width needed. Consecutiveness is not required.

Indeed for each such c the polynomial Q_c in j has rational roots and can be factored in Z[j] as k L_1 L_2 with integer linear forms, by Gauss's lemma. If |k|=1, a positive prime value needs one of |L_i| to be 1; if |k|>1 it needs both to be 1 (and |k| prime). If the quadratic opens up and the roots are distinct, only outside their interval is the product positive. On each exterior ray both absolute linear factors are strictly increasing with distance from the roots. Among integer points of that ray only the closest can be prime: by the next integer both factors have grown by at least one. The argument also works for coincident roots. If the quadratic opens down, only the interval between its two roots has positive values; each of the two absolute linear factors is strictly monotone there, so each can equal 1 at at most one integer index. A downward quadratic with a double root never gives a positive value. Finally, for D>0 and S>=D/2 the vertex is at or left of zero. On j>=0 the left exterior ray is no longer available, giving at most one prime per reducible offset.

## Combining with the irreducible wheel

Write r for the number of irreducible offsets. When r=0 the length is bounded directly by the count above. Otherwise choose a distinct odd splitting prime p_c for each irreducible offset, avoiding 2D and its discriminant. For each pick a root of Q_c mod p_c. As in the [bounded-offset CRT argument](https://github.com/eliottcassidy2000/math/blob/e1f720ef52c7f0082ab51269e45f4ea7cb15c02e/research/heraclitus-gilbreath-bounded-cumulative-error-prime-blocks.md), the roots combine into one index class modulo P=prod_c p_c. At an index in this class no irreducible offset can give a prime greater than max p_c. If all endpoints exceed max p_c, at most 2s such indices can occur, or s in the increasing case. Thus
```
K+1 < (2s+1) P              (general; equivalently K+1 <= (2s+1)P−1)
K+1 < (s+1) P               (increasing case).
```
The strict bounds hold because any interval of M P integers has M members of every class mod P. In particular square-discriminant levels cost only a linear factor, not a fresh prime or a factor of log-height in the CRT period. The statement is for the assumed endpoint model; it does not derive that model from a bad Gilbreath boundary.
