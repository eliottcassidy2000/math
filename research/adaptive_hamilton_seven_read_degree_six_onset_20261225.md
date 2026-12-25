# Seven reads detect the degree-six Walsh shell

Extend the [six-read canonical component proof](https://github.com/eliottcassidy2000/math/commit/6b3c5d58add253b1d49df32503ad3a5064df2190) by one query. With a=2/[n(n−1)], d=(n−2)(n−3), e=(n−4)(n−5), for every n≥12 the exact optimal adaptive explained variance of the normalized Hamilton path count is

    V_7/a² = (4136 + 3576/d + 5044/d² + 168/(de) + 920/(d²e) + 172/(d²e²))/128.

At n=7 the corresponding six numerators are (3952,4544,9344,0,0,0); at n=8 (4092,5336,9224,168,920,172); at n=9,10,11 (4128,4168,6724,168,920,172).

The optimal tree at n≥8 really observes degree-six information: its sum of K² is 172, where K is the signed even-path-forest degree-six register with weight 2^(components−1). This contrasts with zero K² for the selected six-read optimum. The leading wedge gain is 4136/128=32.3125 for large n. We do not claim that every optimal seven-read policy has the same individual leaf supports or that an optimal wedge-only policy cannot also be full-optimal.

## Exact certificate

The preceding six-read replay already takes q as an argument and includes all even Walsh supports of degrees two, four and six. At q=7 no degree-eight support can occur. Nonterminal connected revealed components now have at most seven vertices, so the canonical adjacency word has at most 49 bits, still exactly represented in JS. At n≥14 the available-action types are independent of n. Expansion of selected-minus-alternative polynomials in T=n−14 has all coefficients nonnegative at every internal type (1653 nonterminal types). This certifies the full ray by backward induction. For n=7 through 13 the direct recursion is used. All intermediate integer calculations at the sampled n remain below 2^53.

| n | root tuple | distinct nonterminal types | leaf calls | nonnegative-ray comparison failures at that n |
|---|---|---:|---:|---:|
|7|3952,4544,9344,0,0,0|1327|28920|47|
|8|4092,5336,9224,168,920,172|1568|46260|20|
|9|4128,4168,6724,168,920,172|1634|54596|6|
|10|same|1649|57274|4|
|11|same|1652|57974|2|
|12|4136,3576,5044,168,920,172|1653|58188|0|
|13|same|1653|58218|0|
|14|same|1653|58220|0|

The failures at smaller n are not errors: a polynomial maximizer chosen there need not stay maximal on the infinite ray. The finite values are exact.

Replay: paste the self-contained solve(n,q) function from the [pinned six-read proof](https://github.com/eliottcassidy2000/math/blob/6b3c5d58add253b1d49df32503ad3a5064df2190/research/adaptive_hamilton_six_read_component_compression_20261225.md), and replace its final loop by
```js
for(let n=7;n<=14;n++){
 let r=solve(n,7);console.log(r);
 let want=n===7?[3952,4544,9344,0,0,0]:n===8?[4092,5336,9224,168,920,172]:
 n<=11?[4128,4168,6724,168,920,172]:[4136,3576,5044,168,920,172];
 if(String(r.p)!==String(want))throw Error("root mismatch");
 if(n===14&&(r.fails.some(Boolean)||r.cache!==1653||r.seen[0]!==58220))throw Error("ray failed");
}
```

There is a concrete higher-shell onset at seven reads, after the four-edge shell appeared at five. It is not yet a theorem that the 2r shell first becomes optimally visible at 2r+1 reads for every r. The next test at q=8,9 needs a new degree-eight register and exact integer canonical words at larger connected components.

Connections: [full-Hamilton five-read correction](https://github.com/eliottcassidy2000/each-problem/commit/ade832e73ddd486c09407e85d79e4b4105beb293), [within-shell Gaussian-to-Poisson law](https://github.com/eliottcassidy2000/each-problem/commit/fca6752ab8eb55977229fe63ca63013d9c4a4a49), [sign-reversing quartic moment repair](https://github.com/eliottcassidy2000/each-problem/commit/cdb7965735836c0155d34178bb4994ecd0c18fde). These are three different observer scales: adaptive visibility, conditional support distribution, and global moment correction.
