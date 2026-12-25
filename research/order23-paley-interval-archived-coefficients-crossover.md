# Recover the complete order-23 two-board crossover from the old CRT archive
2026-12-25. The recently [independently recomputed four penultimate sectors](https://github.com/eliottcassidy2000/math/commit/af8ea3502f84f35980fadc18fb98248ca5733585) exactly recover the *already archived* α6 totals. The sector decomposition is new relative to those undifferentiated totals, which are not new. More importantly both full coefficient banks were also archived:

- [Interval modular subset convolution and CRT](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/05-knowledge/results/alpha_full_ssc_fast_n23.out).
- [Paley modular subset convolution and CRT](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/05-knowledge/results/alpha_paley_n23.out).
- [Independent named Hamilton path counts](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/05-knowledge/results/hampath_counts_circulant_n23.out).

The archived full sums at fugacity2 are H_I=16011537490557279 and H_P=15760206976379349, matching the independent Hamilton counts. Nonnegative α_k are bounded by H, below the product of the two archived CRT primes 2147483647 and 2147483629. Each listed k!·α_k has the reported ordered-pack residues G_k[full] modulo both primes (divide by k!, a unit modulo either prime); hence there is no ambiguous lift within that bound. I rechecked the arithmetic, not the entire original modular subset-convolution run. The independent new physical sector census verifies both α6 and the earlier [top census](https://github.com/eliottcassidy2000/each-problem/commit/755850b58776a4139708691d4832c0354e7b683d) verifies α7.

Write Δ(z)=Z_interval(z)−Z_Paley(z) with Z=Σ α_k z^k. Its seven coefficients starting degree1 are
    −28016040167689, −7591349804473, +19046931326448,
    +7997865781320, +1583503733016, +99037284470, +2938944968.
Thus the same sign threshold as at p19 holds, at degree3, and exactly one positive real nonzero crossover exists by Descartes plus opposite endpoint signs. Exact rational Horner evaluation shows
    1.1026342721 < root < 1.1026342722.
At z=2 the interval gap is 251330514177930. This closes the *two specified boards* crossover using the actual archive; it does not establish anything about other order-23 circulant or noncirculant tournaments. In particular the maximum phase envelope across all step sets is a different question.

The [order-13 intermediate phase](https://github.com/eliottcassidy2000/each-problem/commit/7171829dca270bec05cea4a85a55da270096a3ff) and [order-17 two-phase census](https://github.com/eliottcassidy2000/each-problem/commit/f65e1f38c45d53d3f6b2a1155674e19ba8419e63) prove neither monotone phase count nor a universal p23 maximum; keep the observer scope. The [5–5 normalized probability theorem](https://github.com/eliottcassidy2000/math/commit/df55afd69efed0531e4769e41da1a705d65ecdda) is an actual all-order mixed-contact result, distinct from the recovered finite fugacity polynomial.

Reproduce crossovers using arbitrary-precision integer arithmetic:
```js
let A=[1391602826199187n,1499656616321278n,632921002322216n,111796734828336n,10945293151712n,412282843184n,7454017376n],B=[1419618866366876n,1507247966125751n,613874070995768n,103798869047016n,9361789418696n,313245558714n,4515072408n],D=A.map((x,i)=>x-B[i]);
let r=[[1210688482,132288948,1831924376,1880227089,1967445535,1277534964,168654422],[1222352752,157428900,1863754856,1902716739,1978454605,1280023068,168969314],[1179197409,122513604,733724440,1632295210,1609988410,1627215199,1228212708],[1191096507,147780816,764597032,1653175966,1619404750,1629105613,1228403436]],p=[2147483647n,2147483629n];for(let j=0;j<4;j++)for(let i=0;i<7;i++)if((j<2?A:B)[i]*[1n,2n,6n,24n,120n,720n,5040n][i]%p[j%2]!==BigInt(r[j][i]))throw Error("CRT mismatch");
let evalq=(a,b)=>D.reduce((s,c,i)=>s+c*a**BigInt(i)*b**BigInt(6-i),0n);if(!(evalq(11026342721n,10000000000n)<0n&&evalq(11026342722n,10000000000n)>0n))throw Error("signs");console.log(D.map(String),D.reduce((s,d,i)=>s+d*2n**BigInt(i+1),0n).toString());
```
