# Occurrence scale for the admissible depth-45 witness

[Nemenyi's cap-five certificate](https://github.com/eliottcassidy2000/math/blob/0c5304a77358b66202e4dc1e833b8662fd7fd287/05-knowledge/results/nemenyi_gilbreath_prime_cap_five_sharp_binary_depth46_20261212.md) exhibits a 46-gap word that passes all residue tests and reaches normalized apex 2 at depth 45. Its exact occurrence among consecutive primes is conditional. The fixed-tuple Hardy–Littlewood main term gives one reason not to expect a modest prime scan to find this particular witness.

Let H be the 47 ordinary offsets obtained by doubling the half-gap prefix sums of the published word, including 0. Its diameter is 292. Independently the literal integer fold gives apex 2. With nu_p the number of H residues modulo p its singular series is
\[
 \mathfrak S_H=\prod_p(1-\nu_p/p)(1-1/p)^{-47}.
\]
At p=2,3,5,7,11,13,17,19,23,29,31,37,41,43,47 the occupancies are 1,2,4,6,10,12,16,18,22,27,29,32,30,35,33. All larger primes automatically omit a residue; for p>292 all offsets are distinct.

Truncating at 10^6 gives log(S)=57.8655258835..., or log_10(S)=25.1306785837.... The omitted factors all have negative log. From the logarithm's series at p>10^6,
\[
 0\le-\log\{(1-47/p)(1-1/p)^{-47}\}
 \le \frac{47^2}{2p^2(1-47/p)}.
\]
Even summing over all integers past 10^6 gives error less than 0.001105 on the natural-log scale. The large-X branch of S X/(log X)^47=1 therefore crosses at log_10 X about 81.79 (error less than 0.001 from truncation, aside from ordinary numerical rounding). This is a scale from a fixed-pattern main term, not a finite-X estimate, a first-occurrence prediction, or a lower bound on any prime realization. It does not count other words with the same apex.

Under the Hardy–Littlewood asymptotic for H itself, the consecutive realizations of this word have the same leading term. The unrestricted translate count is asymptotic to S_H X/(log X)^47. For any unmarked offset u strictly between the endpoints, translates with u also prime are O_H(X/(log X)^48) by the fixed-tuple upper-bound sieve (or finitely many if the enlarged tuple is inadmissible). Sum over the finitely many u. Thus demanding that no intermediate prime appear changes only a lower-order term. The published CRT argument instead gives conditional infinitude without a quantitative main term, using the prime-linear-forms conjecture.

Replay for the truncated series, using the previously published witness:
```js
const w="5123432151545151545154545433243533432123151215";
const H=[0]; for(const d of w) H.push(H.at(-1)+2*(+d));
let v=Array.from(w,Number);
while(v.length>1)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
if(v[0]!==2||H.length!==47||H.at(-1)!==292)throw Error("witness");
const M=1000000,f=new Uint8Array(M+1);let logS=0;
for(let p=2;p<=M;p++)if(!f[p]){
 for(let j=p*p;j<=M;j+=p)f[j]=1;
 const nu=p>H.at(-1)?H.length:new Set(H.map(x=>x%p)).size;
 if(nu>=p)throw Error("inadmissible");
 logS+=Math.log1p(-nu/p)-H.length*Math.log1p(-1/p);
}
let lo=47,hi=600;
for(let i=0;i<100;i++){const x=(lo+hi)/2;if(x-47*Math.log(x)+logS>=0)hi=x;else lo=x;}
console.log({logS,log10X:lo/Math.LN10});
```
