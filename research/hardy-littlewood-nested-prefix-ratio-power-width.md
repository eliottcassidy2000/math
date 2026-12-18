# Two nested Armstrong-style reads remove the rate from the far-edge twin rectangle

The [older reciprocal envelope](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) uses one actual four-prime rectangle and needs a relative error smaller than the normalized last-window length. With two rectangles on the *same* late window, one can divide out their common late count before any limiting argument. The new test uses qualitative relative errors and works even in a far-edge band of width a fixed positive power of X. The forecasts on actual primes are still open.

## The double-read theorem

Let A(X) count twin starts p<=X, and V(X)=s₂∫₂^X du/log²u with s₂=2C₂. Let R be continuous, strictly increasing and unbounded, with R(X)<X eventually, and write R² for composition. Let S be continuous, with 2<S(X)<X eventually and S(X)→∞. Suppose that, for all sufficiently large real X, the two true four-prime counts satisfy

    A(R^j(X)) [A(X)−A(S(X))]
      = (1+e_j(X)) V(R^j(X)) [V(X)−V(S(X))],  j=1,2,
    e_j(X)→0.

For disjoint rectangles require R(X)+2<S(X), as in the applications. Then A(X)∼V(X), which implies the [normalized Hardy–Littlewood triangle-deficit bound](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md). No short-interval sieve or a priori boundedness of A/V is needed for this implication.

Proof. Write a=A/V, b=V(S(X))/V(X), and m=[A(X)−A(S(X))]/[V(X)−V(S(X))]. All the measured factors are positive eventually by hypothesis. At Y=R^(−1)(X), divide the two reports from the same late window:

    a(X)/a(R(X)) = (1+e_1(Y))/(1+e_2(Y)).

Multiply it by the first report at X. Thus a(X)m(X)=1+e(X) with e(X)→0, without paying for the shortness of the late window. Now a(X)=b a(S(X))+(1−b)m(X). If a(X)≥1, then m(X)≤1+|e(X)|; if a(X)≤1, then m(X)≥1−|e(X)| for sufficiently large X. In the first case subtract 1 from the recurrence, and in the second subtract the recurrence from 1. Both give

    |a(X)−1| ≤ b |a(S(X))−1| + (1−b)|e(X)|.

Fix a large cutoff T. Following S backwards crosses T in finitely many steps: on any compact interval above T, X−S(X) has a strictly positive minimum. The products of b telescope to V(X_stop)/V(X)≤V(T)/V(X). The weighted errors sum to at most sup_(u≥T)|e(u)|. The stopped address is bounded away from 2 uniformly when T is large because S(X)→∞, so its error is bounded. Send X→∞ then T→∞. If R(X)=X^α and e_j(X)=O((log X)^−γ), the same bound with T=√X gives a(X)−1=O((log X)^−γ): e_j(R^(−1)(X)) have the same order and the stopped contribution is ≤O(V(√X)/V(X)) using the qualitative conclusion and S(u)→∞.

For 0<α≤β<1 take R(X)=X^α and S(X)=X−X^β. Both tests now use only separations X−O(X^β). Their expected counts are of orders X^(β+α)/log⁴X and X^(β+α²)/log⁴X. Thus a qualitative asymptotic on two explicit aggregates of actual four-prime patterns suffices, at every fixed power-width exponent β>0. This is not equivalent to the ordinary qualitative Hardy–Littlewood twin asymptotic: subtracting global counts does not establish a local count in such a short window. It trades a second measurement for removal of the required rate. The two rectangles must use the same late endpoints; independent shifts do not supply the ratio.

## Inverting the radix count axis, exhaustively

The requested list is the count of positive base-b Armstrong fixed points for b=2,...,16, not the fixed-point values themselves. We used the [archived forward census](https://github.com/eliottcassidy2000/math/blob/2aa2795e4ccfb3ffb580d9a46a1ee43235e704ea/research/narcissistic-radix-counts-2-to-16-numerology-and-carry-atlas.md) as input, and ran the reverse question for **all** lengths and bases. The right-hand column excludes one-digit fixed points. For an integer N a multidigit representation necessarily has 2<=b<=N, so division with remainder followed by an exact integer power-sum certifies the entire right-hand column. The multidigit count in the forward census is N−(b−1); s is the aliquot sum.

| b | N | Multidigit count | Factorization of N | s(N) | Binary N | Bases in which N itself is multidigit Armstrong |
|---:|---:|---:|---|---:|---|---|
| 2 | 1 | 0 | – | 0 | 1 | none |
| 3 | 5 | 3 | 5 | 1 | 101 | 3: digits (1, 2) |
| 4 | 11 | 8 | 11 | 1 | 1011 | none |
| 5 | 17 | 13 | 17 | 1 | 10001 | 3: digits (1, 2, 2); 13: digits (1, 4) |
| 6 | 30 | 25 | 2·3·5 | 42 | 11110 | none |
| 7 | 59 | 53 | 59 | 1 | 111011 | none |
| 8 | 62 | 55 | 2·31 | 34 | 111110 | 4: digits (3, 3, 2) |
| 9 | 58 | 50 | 2·29 | 32 | 111010 | 17: digits (3, 7) |
| 10 | 88 | 79 | 2·2·2·11 | 92 | 1011000 | none |
| 11 | 134 | 124 | 2·67 | 70 | 10000110 | 7: digits (2, 5, 1) |
| 12 | 87 | 76 | 3·29 | 33 | 1010111 | none |
| 13 | 201 | 189 | 3·67 | 71 | 11001001 | none |
| 14 | 103 | 90 | 103 | 1 | 1100111 | none |
| 15 | 203 | 189 | 7·29 | 37 | 11001011 | none |
| 16 | 293 | 278 | 293 | 1 | 100100101 | 138: digits (2, 17) |

Exactly six count values return as multidigit points (five is the only same-base return). There are seven representations: four of length two and three of length three. The new length-three check adds 17=122 in base 3 and 62=332 in base 4, and completes the already known 134=251 in base 7. Thus 62's 3-mod-4 factor excludes the Gaussian two-digit chart without excluding it from the next chart. In base 4, 62=3·4²+3·4+2=3³+3³+2³. The two 2:3 factor pairs (58,87)=29(2,3) and (134,201)=67(2,3) both separate under the all-length reverse read. The aliquot return 30→42, 62→34 versus 58→32, and the equal forward multidigit counts 189 at bases 13 and 15 are separate invariants, not prime statistics.

```js
const N=[1,5,11,17,30,59,62,58,88,134,87,201,103,203,293];
const matches=[];
for (const n of N) for(let b=2;b<=n;b++){
  const d=[]; for(let x=n;x;x=Math.floor(x/b)) d.unshift(x%b);
  if(d.reduce((s,x)=>s+BigInt(x)**BigInt(d.length),0n)===BigInt(n))
    matches.push([n,b,d]);
}
if(JSON.stringify(matches)!==
 '[[5,3,[1,2]],[17,3,[1,2,2]],[17,13,[1,4]],[62,4,[3,3,2]],[58,17,[3,7]],[134,7,[2,5,1]],[293,138,[2,17]]]')
  throw Error(JSON.stringify(matches));
```



**Base-15 correction.** The table above treats the user-supplied historical row as input. The subsequent [audited positive census](https://github.com/eliottcassidy2000/math/blob/77d61ab3255ef54a323e3265db26edf8fa24e48a/research/armstrong-carry-middle-prime-band-twin-deficit.md#term-by-term-numerical-cross-index) has 202 in base 15, not 203. The corrected entry has 188 multidigit points, factorization 2·101, aliquot sum 104, binary word 11001010, and no multidigit Armstrong return in any base. As a result the old equality of the base-13 and base-15 multidigit counts applies only to the historical row. The six all-length reverse-return values are unchanged. Including the trivial one-digit 1, the count values that are fixed in their own indexed radix are 1 and 5; five is the only same-base multidigit return.

The digit lesson isn't that radix counts forecast primes: it is that two reports with a common factor can be compared **before** collapsing onto a single statistic. [The digit wheel](https://github.com/eliottcassidy2000/math/blob/2aa2795e4ccfb3ffb580d9a46a1ee43235e704ea/research/armstrong-radix-counts-blind-digit-wheel-and-twin-proof-dictionary.md) separates the histogram from the parity-of-position mark; the twin rectangle separates the shared late count from its two early addresses. The [fixed-octave two-forward pooling theorem](https://github.com/eliottcassidy2000/math/blob/2aa2795e4ccfb3ffb580d9a46a1ee43235e704ea/research/hardy-littlewood-twin-deficit-two-forward-block-pooling.md) also removes a reciprocal mode, but uses macroscopic blocks; the nested-prefix identity above is what allows arbitrarily thin power-width bands.

AI-assisted research, Dec 18, 2026.
