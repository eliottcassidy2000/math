# Sharp primitive-grid growth for the three-tile Mondrian ladder

For the [transposed three-tile ladder](https://github.com/eliottcassidy2000/math/blob/c11300ae133bc1e5d2b514e1c48814525500190a/research/mondrian-infinite-three-tile-closure-ladder.md) from the 42-piece seed, the [linear-bit estimate](https://github.com/eliottcassidy2000/math/blob/abb6f9325f99bd3fb25b9da5d996bbfc48db3b96/research/mondrian-three-tile-transpose-ladder-coordinate-bits.md) sharpens to
\[
 \log D_k=k\log 2+\vartheta(k)+O(\sqrt{k}),
 \qquad k=42+3j,
\]
where \(D_k\) is the primitive integer side and \(\vartheta(k)=\sum_{p\le k}\log p\). Thus the exponential constant is \(1+\log 2\) here as well, for this specific construction rather than the unknown minimum over all layouts.

Let \(X_m,Y_m\) be the lcms of all reduced horizontal and vertical coordinate denominators in the unit square. Put \(k=m+3\), and write \(\operatorname{den}\) for positive reduced denominator. There are exact recurrences:
\[
 X_k=\operatorname{den}\frac{m+1}{(m+2)Y_m},\qquad
 Y_k=\operatorname{lcm}\left(k,\ 
 \operatorname{den}\frac{2m+3}{(m+1)k},\
 \operatorname{den}\frac{m(m+2)}{(m+1)kX_m}\right).
\]
Indeed each axis's coordinates generate an additive subgroup \((1/X_m)\mathbb Z\) or \((1/Y_m)\mathbb Z\), because they include 1 and their denominator lcm is the indicated one. The hole scales the transposed coordinates by the two displayed scale factors; the horizontal origin remains zero. The vertical shift \((2m+3)/[(m+1)k]\) is itself a level, so it cannot cancel the denominators of the transported vertical differences. The other frame is accounted for by \(1/k\), the shift and the boundary. The seed has \(X_{42}=381150,Y_{42}=2257920\).

## Each large odd prime appears once

In fact \(v_p(D_k)=1\) whenever \(p>\max(42,\sqrt{k})\) is prime and \(p\le k\). No \(p^2\) term occurs in the step coefficients, and the consecutive multiples \(r\) of \(p\) are more than six apart. Track two channels that follow the transpose, so outside the affected stages their valuations stay fixed. The channel labelled \(X\) is the horizontal channel at even-indexed steps (even stage count \(m\)), and the vertical channel at odd-indexed steps.

A multiple \(r=m+1\) adds one to the output vertical valuation and subtracts one from the output horizontal valuation with floor zero, after following the incoming channels. The birth denominator in the vertical recurrence cannot increase this maximum. A multiple \(r=m+2\) does the reverse. A multiple \(r=m+3\) adds one to the vertical valuation (after transposition); the subtraction on the other channel occurs at the next step, where that same multiple is now \(m\) in the numerator. If the ladder stops just after the boost the subtraction has not been applied, but the primitive prime power still has the stated bound. In all three cases an odd \(r\) boosts the tracked \(X\) channel and an even \(r\) boosts the tracked \(Y\) channel, as is seen from the parity of the incoming stage \(m\). Successive multiples alternate parity because \(p\) is odd. Starting from the \(p\)-free seed, the completed events therefore alternate the pair of valuations \((1,0)\) and \((0,1)\). During a split event they can temporarily both be 1, but the maximum is still 1. Every \(r\le k\) has performed its boost by the current stage.

## Small-prime and dyadic terms

Use the [paired scale products](https://github.com/eliottcassidy2000/math/blob/abb6f9325f99bd3fb25b9da5d996bbfc48db3b96/research/mondrian-three-tile-transpose-ladder-coordinate-bits.md) and include each birth coordinate and transported translation as a separate summand. For odd \(p\ne3\), the numerator and denominator each have three matched step-six progressions across any consecutive paired block. Their valuations differ by \(O(1+\log k/\log p)\) from one progression to the next: for each \(p^a\) the divisibility count differs by at most one. For \(p=3\), precisely one progression on each side contains multiples of 3. Divide both progressions by 3; their common factor cancels and the new step is two, so the same discrepancy bound applies. Unpaired steps and the birth/shift rational factors have the same order of denominator cost. Sums use the maximum of the denominator valuations, not their sum. By the prime number theorem bound on the number of primes up to \(\sqrt k\), all small odd terms together contribute \(O(\sqrt{k})\), as does their share of \(\vartheta(k)\).

At \(2\), the paired-block denominator has at most one factor for each even integer up to \(k\), so its cost is at most \(k+O(\log k)\), including a birth term or unpaired step. The transported vertical difference of the original seed uses all successive even denominator factors from a fixed starting point, giving at least \(k-O(\log k)\) bits by \(v_2(k!)=k-s_2(k)\). A final unpaired transpose does not cancel the inherited factor at 2. Therefore \(v_2(D_k)=k+O(\log k)\). Combining this with the large-prime claim proves the formula.

The following independently replays the denominator recurrences and the large-odd-prime identity through 2100. The asymptotic claim uses the alternating-channel argument, not the finite scan.

~~~js

const g=(a,b)=>b?g(b,a%b):a,l=(a,b)=>a/g(a,b)*b, den=(a,b)=>b/g(a,b);
let X=381150n,Y=2257920n;let checks=0;
function ptest(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
for(let m=42;m<2100;m+=3){
 const a=BigInt(m),k=a+3n;
 const xx=den(a+1n,(a+2n)*Y);
 const yy=l(l(k,den(2n*a+3n,(a+1n)*k)),den(a*(a+2n),(a+1n)*k*X));
 X=xx;Y=yy;const D=l(X,Y);
 for(let p=Math.max(43,1+Math.floor(Math.sqrt(Number(k))));p<=k;p++)if(ptest(p)){
   const z=BigInt(p);if(D%z||D%(z*z)===0n)throw [m,p];checks++;
 }
}
if(checks!==111015)throw Error('range coverage');
console.log(checks);
~~~
