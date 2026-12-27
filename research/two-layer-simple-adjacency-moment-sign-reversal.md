# Simple adjacency reverses the leading two-layer spectral moment correction

Take the two-layer chart metagraph with Q fixed available sidecar colors, no color flips, and shared relabeling. Put B=binom(m,2), N=2B, p=2^(−2(m−2)), α=Bp/Q. Let A be simple adjacency, W the weighted cube quotient, and write τ for normalized trace. Let Z be standard normal and Z_N the sum of N independent fair signs divided by sqrt(N). For every fixed polynomial f,
```
τ f(W/sqrt(N)) − E f(Z_N) =  (p/(2Q)) E f''(Z) + o(p),
τ f(A/sqrt(N)) − E f(Z_N) = −(p/(4Q)) E f''(Z) + o(p).
```
In particular the second moment corrections are +p/Q and −p/(2Q). These are polynomial-test asymptotics, not a total-variation theorem for simple adjacency and not an extremal spectral-gap result.

## Weighted term

The [signed transposition term](https://github.com/eliottcassidy2000/math/commit/6b4b6b02b9a88b930cb821682e3d5a04837c81ff) is α/4 times the second unit difference of the law of X+Y with X~Bin(R,1/2), Y~2Bin(K,1/2), K=2(m−2), R=N−2−2K. Apply it to f((N−2j)/sqrt(N)). Two discrete integrations by parts yield the second difference of f, with step −2/sqrt(N). Its leading value after averaging is (4/N)E f''(Z): the standardized X+Y converges to a Gaussian with every fixed moment. All other permutations and Burnside normalization have exponentially smaller errors even after the polynomial factor from f's maximum on the bounded spectral interval. This proves the first formula.

## Clean twin neighborhoods

For each fixed walk length k, discard roots near which there is a relabeling other than the one named common twin transposition at displacement at most 2k+2. A single nontransposition or two distinct near transpositions impose a join of rank at least two, with two independent sets of exterior contact constraints. The bounded mismatches and the radius-k neighborhoods cost polynomial factors, so the resulting exceptional mass is O(poly(m)2^(−4m)). Higher automorphisms are absorbed by the same class-weighted estimates. Neighborhoods of the remaining affected roots are rigid, since an actual automorphism within k steps would have displacement at most 2k from the root. In these neighborhoods the symmetric conjugate of W is W itself. The class proportion of clean affected roots is α(1+o(1)), with an exponentially smaller absolute error.

At a clean root, exactly one parallel pair is identified, namely flipping the twin arc in either layer. Write A=W−M locally, where M is the matching of its two affected classes, with weight one. In a literal lifted walk a step of M can be represented by toggling the twin arc in the first layer. This is possible only while the two named sites remain twins. A closed walk lifts to either the original orientation or its common transposition. Those targets differ at precisely the two twin arc bits.

## Closed-word count

All odd moments vanish by bipartiteness. Fix even k≥2. In a trace term containing one M, cyclically start with it. The k−1 remaining cube flips must hit a prescribed one-bit target, and there are two such targets. Each allows
`(k−1)(k−3)!! N^(k/2−1) + O_k(N^(k/2−2))`
words, by choosing the singleton required coordinate and pairing the other positions into distinct free coordinates. There are k positions for the M step.

For a term with two M steps, cyclically start at one of them. To leading order all ordinary flip positions are paired on distinct coordinates fixed by the transposition, disjoint from the twin bits. They do not break the twin condition at the second M step. There are N−O(m) such coordinates, giving
`(k−3)!! N^(k/2−1)(1+O_k(1/m))`
words for each of the binom(k,2) position pairs. Using any nonfixed or twin coordinate in a free choice loses a factor O(1/m). Ending at the transposed orientation also costs a free coordinate in this case, because that target needs both twin bits odd among the ordinary flips.

With r≥3 M steps, all those steps still toggle the same fixed twin bit in a lift. At most floor((k−r)/2) free paired coordinates can be chosen from the remaining positions (an odd remainder necessarily spends a singleton at a prescribed target coordinate). Thus every such trace term is O_k(α N^(k/2−2)). Exceptional walks through the discarded roots cost only the exponentially smaller mass times a polynomial walk bound.

Taking the alternating signs in (W−M)^k, the total correction from making the graph simple is
```
α/N · [−2k(k−1)+binom(k,2)] (k−3)!!
  = −(3α/(2N)) E[(x^k)''(Z)]
```
at scale N^(k/2), plus o(p). Together with the weighted term α/N·E[f''(Z)] this proves the claimed sign and factor. For k=2 the convention (−1)!!=1, and the calculation is also immediate from losing 4−1=3 in the squared adjacency contribution of each affected row.
