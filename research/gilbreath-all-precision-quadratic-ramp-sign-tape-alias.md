# No fixed low-bit precision sees the whole translated Gilbreath height

Extend [the height-five prime rival](https://github.com/eliottcassidy2000/math/blob/1d133f33403fb1c09f41ff558a1f60459b444f7e/research/gilbreath-dyadic-leading-carry-height-five-prime-rival.md) and [the single-last-gap union wheel](https://github.com/eliottcassidy2000/math/blob/5c07c47950e357cd3520da1601f8912dc331d3a4/research/gilbreath-marked-reflection-bit-and-prime-packet-rival.md). For every \(k\ge2\), there are arbitrarily large dyadic marked depths where a height-one template and the smallest higher height \(1+2^k\) have **identical complete sign tapes**, identical complete absolute-difference triangles modulo \(2^k\), and pass all prime wheels jointly. This concerns translated half-gap triangles, not the original fixed prime wall.

Take \(T=2^r\) and the two words \((1,2,4,\ldots,2(T-1),\,2(T-1)+\delta)\), with \(\delta_0=-4,\ \delta_1=-(2^k+4)\). Take \(T\) large enough that both gaps are positive. The first even-tail difference row is constant 2 except for its last entry \(|\delta|\). The second has just the last entry \(|\delta|-2\) nonzero, and that entry travels up the leftwards dependency boundary. Thus the two words and their successive differences differ at only one registered position in each row, by \(2^k\) in magnitude. The bulk comparison signs are identical: the last top comparison is a decrease in both, the last comparison one row later is an increase in both, and the remaining bulk contains one last positive entry and otherwise zero. The leftmost 1 survives to depth \(T-1\) in both, and the last comparison is with \(2\) versus \(2+2^k\), in both cases greater than 1. The final apices are \(1\) and \(1+2^k\). This is an actual same-sign-tape example, not a formal independent assignment of difficult flags.

## Common wheel and prime-residue marks

Relative to the second prime, the offset sets are \(-2\), the quadratic prefix \(2j(j+1)\) for \(0\le j<T\), and the tail \(2T(T+1)+2(\delta-2)\). The full raw prime tapes agree modulo \(2^{k+1}\) at the same origin; each half-gap edit is multiplied by two on passing to the primes. At every \(p\ge7\) the admissibility check is the same as in the height-five construction: size at most \((p+1)/2+3<p\) for \(p\ge11\), and at 7 the left endpoint is already in the quadratic image, so only two extra residues are possible. Both pass at 2.

At 3 the prefix and left endpoint leave out 2; at 5 they leave out 1. The control offset shift \(2(\delta_0-2)=-12\) introduces neither omitted residue. The rival's shift is \(-2^{k+1}-12\). Checking \(T\bmod3\) and \(T\bmod5\) yields precisely the permitted classes below (and these are sufficient for the union):
```
k mod 4      r mod 4
0            3
1            0,2
2            1,3
3            2
```
Since \(r\) can be arbitrarily large within each class, every fixed bit precision has an unbounded dyadic alias carrying the same signs all the way. The [guarded prime construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) can protect each admissible template separately; turning those templates into actual consecutive primes across all precisions remains conditional on the prime-tuples input, and the union wheel is not itself a primality assertion.

## A genuine depth-four height-nine witness

For \(k=3\) one may instead take \(\delta_1=+12\) at \(T=4\), still agreeing with the control modulo 8 in half-gaps. This variant keeps all **odd-edge** flags, not all bulk signs. It is prime-realized:
```text
62,297     62,299     62,303     62,311     62,323     62,327
4,027,817   4,027,819   4,027,823   4,027,831   4,027,843   4,027,879
```
The half-gap words are \((1,2,4,6,2)\) and \((1,2,4,6,18)\), with the same raw prime residues modulo 16. The named apices are 1 and 9, both first differing from one another at depth four. Direct trial division checks all included and excluded odd terms; the absolute-difference rows give final neighbors 2 and 10, agreeing modulo 8.

For transfer, [first-hit XOR marking](https://github.com/eliottcassidy2000/math/blob/5c07c47950e357cd3520da1601f8912dc331d3a4/research/gilbreath-marked-reflection-bit-and-prime-packet-rival.md) preserves schedule even when final parities merge, [nonlinear dyadic tiling](https://github.com/eliottcassidy2000/math/commit/6005a7c5f7554593817ed5b000a420287e3343b8) distinguishes a genuine height carry from a parity tiling, and [Mondrian precision separation](https://github.com/eliottcassidy2000/math/blob/2f2c740d7d90faa837d89c199e57ecc3b534d69d/research/mondrian-24-shifted-chart-mixed-precision-pareto.md) prices exact magnitude independently of detecting a chart. In this isolated-edge family, the last positive even neighbor gives a monotone exact first-exit test (2 versus at least 4); no bounded bank of its low bits can substitute for that comparison.
