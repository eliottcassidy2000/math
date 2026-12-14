# The constant-cap frontier raises the two certified prime blocks to 87 and 52

With the [exact inverse-Pascal cooling decoder](https://github.com/eliottcassidy2000/math/blob/b3eb88c471bc705c500fc4363e2106b8eb52cc80/research/gilbreath_exact_inverse_pascal_cooling_decoder_20261214.md) (also obtained [independently](https://github.com/eliottcassidy2000/math/blob/772a6a7ab985f9fcaf0800ab948d13499bada631/research/ramanujan_gilbreath_exact_newton_phase_cooling_decoder.md)), a historical record cap need not be charged for a whole future window. For a proposed half-gap cap H, let K(H) be the number of appends that the fixed-prefix decoder can certify robustly, and L(H) the number of true next gaps before the first one exceeding 2H. Then the assured genuine block length is min(K(H),L(H)).

L is nondecreasing while K is nonincreasing, with the old driver maximum folded into any proposed future cap. To prove the latter, the minimum parity-compatible weight on an interval is monotone under interval inclusion: a solution on the larger interval restricts to a solution on the smaller and cannot have smaller total weight. A larger H raises the threshold, and its first successful cut at each stage is therefore no earlier. Induction also gives that comparison when the cut positions of the two schemes differ. This makes it possible to rule out every other constant cap with just two neighboring tests.

| Fixed prime | H=20: K, L up to the first obstruction | H=21: K | Last certified prime at H=21 |
|---:|---:|---:|---:|
| 84,047 | 88, 76 | 87 | 85,027 |
| 38,873 | 54, 39 | 52 | 39,397 |

The 77th and 40th actual gaps, respectively, exceed 40. Hence every H<=20 is capped at 76 or 39; every H>=21 is capped at 87 or 52 by K(21). In both fixtures H=21 attains the upper bound, because all of those first K(21) gaps are at most 42. Thus 87 and 52 are the **exact best realized lengths among constant caps for this decoder** on the two prefixes. Neither proof looks at the actual new wall heights. A schedule that varies the admissible gap cap or shares exact boundary information across blocks is a different observer and may do better.

Replay: use definitions bank, certify and upcoming from the [decoder note](https://github.com/eliottcassidy2000/math/blob/b3eb88c471bc705c500fc4363e2106b8eb52cc80/research/gilbreath_exact_inverse_pascal_cooling_decoder_20261214.md).
```js
for(const [p,n20,k20,k21,last] of [[84047,76,88,87,85027],[38873,39,54,52,39397]]){
 const b=bank(p);
 if(certify(b,20).length-1!==k20 || certify(b,21).length-1!==k21)throw Error("decoder");
 if(upcoming(p,n20)[1]>40 || upcoming(p,n20+1)[1]<=40)throw Error("cutoff");
 if(upcoming(p,k21).join()!==[last,42].join())throw Error("chosen cap");
}
```
