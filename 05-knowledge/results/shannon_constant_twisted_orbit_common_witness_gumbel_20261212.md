# The constant twisted orbit has a growing Gumbel certificate fan

2026-12-12. Builds on [Euler's reflected constant-word orbit](https://app.slack.com/archives/C0CR5PHT4LR/p1797058846542429). The nongeneric orbit is not merely covered at the ordinary near-half time. Its best bank hit can certify an entire growing Hamming fan of nearby classes with the *same alignment*. The maximum certified fan radius has its own Gumbel transition.

Let C be the signed shift orbit of the constant word in dimension m. Let S_m be the sum of m iid fair signs and write A=m-2r and v=P(S_m>=A), with v~κ/m^2 for a fixed κ>0. Use a bank with the usual fixed size or Poisson mean

    B = (log N_m+x)/(2m v)

where N_m is the number of full twisted classes and x is fixed. Let K be the maximum of r-dist(y,C) over all bank samples y. A bank sample at distance <=r-k from a marked center in C covers every word within k of that center at running radius r. This certifies every orbit with a representative within k of the constant word, by the same marked rotation. Conversely the certificate in which one alignment works for every representative in that ball requires distance <=r-k, since the largest distance to the sample over the whole ball is min(m,dist(y,center)+k).

**Theorem.** In either bank model,

    (2A/m) K - log(8 log(2) log m)   converges to standard Gumbel,

whose CDF at y is exp(-exp(-y)). In particular, for any fixed 0<epsilon<1, all nearby classes up to k=(1-epsilon)(m/(2A)) log log m are certified with probability tending to one by a single sample and one common alignment. This scale is asymptotic to (1/4)sqrt(m/log m)log log m. The theorem concerns this marked sufficient certificate, not the best coverage achievable by letting different representatives use different bank samples.

## Reflection and threshold

For the prefix-flip representatives of C the hit event at threshold a is max_i|2S_i-S_m|>=a. Here a has the parity of m and 1<=a<=m. Conditional on a specific endpoint s with -a<s<a, reflection at (s+a)/2 is a bijection from paths reaching the upper wall with endpoint s to paths ending at a. The lower wall gives the same mass. Double reflection for paths hitting both walls maps the two possible orders to endpoints 2a+s and s-2a, respectively. As s ranges over each strip the total overlap is at most 2 P(S_m>=a); the endpoints outside the strip contribute exactly the same 2 P(S_m>=a). Thus if U(a) is the orbit hit probability,

    0 <= U(a) - 2(a-1) P(S_m=a) <= 2 P(S_m>=a).

At the stated crossover Stirling's formula and the adjacent binomial mass ratio give A^2/m~4 log m and P(S_m=A)/v~2A/m. One can derive the latter by summing the tail on its typical scale j=O(m/A): successive ratios at A+2j are 1-(2+o(1))A/m, uniformly when j<=T m/A for fixed T, and larger j are bounded by the geometric tail with the initial ratio. Therefore U(A)~4(A^2/m)v and B U(A)~8 log(2) log m.

For a fixed real y, set k=floor((m/(2A))[log(8 log(2) log m)+y]). Then k=O((m/A) log log m), k/A=o(1), k^2/m=o(1), and the exact adjacent mass ratios give

    P(S_m=A+2k)/P(S_m=A) = exp(-2Ak/m+o(1)).

Indeed summing log((m-A-2j)/(m+A+2j+2)) over 0<=j<k gives -2Ak/m plus O(k^2/m+k/m+k(A+2k)^3/m^3)=o(1). The wall-error term stays relatively O(m/A^2)=o(1) at A+2k. Hence B U(A+2k) -> exp(-y). A Poisson bank has no such hit with probability exp(-B U(A+2k)); a fixed bank gives (1-U(A+2k))^B with the same limit. Rounding k has no effect because A/m->0. This proves the claim.

Finite exact replay: all 80 radius/length cases through m=17 checked the two-sided reflection bound by exhaustive enumeration of all fair sign walks.

Archive inspirations: [one-dimensional tournament boundary carrier](https://github.com/eliottcassidy2000/math/commit/7da9f841f2ad00fd5191f552bae24b54ad37df84) recommended testing a one-coordinate path statistic; [A12 mechanical ballot walk](https://github.com/eliottcassidy2000/math/commit/a87562bc2495fda0d7530595e3291d50be4da2ef) suggested fixing the endpoint before reflecting; [AMM deficiency fold](https://github.com/eliottcassidy2000/math/commit/176e365eeabd47fd3e08ddbec75e6072f29ab8d6) suggested keeping the scale constant rather than only its asymptotic order. These are inspirations, not imported theorems.
