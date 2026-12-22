# Many-toggle pair probes: exact triangular adaptive erasure law

[Euler's three actual span-140 tapes](https://github.com/eliottcassidy2000/math/blob/49edc9378fea55d89502cf0ab365a580e1676af2/research/euler-span140-two-hostile-prime-toggles-sharp-query-gap.md) and the [completed actual same-wheel square](https://github.com/eliottcassidy2000/math/blob/3f36dbaff2d9b2da0239b9a1c62e9da7706bd725/research/gilbreath-span-140-actual-same-wheel-xor-square.md) have identical fixed and adaptive costs in their whole feasible range. Restricting to three cannot lower the adaptive bound: the lower proofs can start with the apex-two corner and use only its two one-toggle neighbors as alternatives. In particular, the three-tape adaptive costs are 3t+1 with no erasure and 3t+e+2 with e≥1, provided 2t+e+1≤10. For the private-reader reduction with or without the shared span, the all-center transcript keeps both one-toggle neighbors alive initially; once one bit is forced, the two residual candidates are the center and the other neighbor. Simulation of the shared span by two private reads and the last-erasure argument from the four-corner proof therefore use no fourth state. The four-corner algorithms work unchanged on three.

Here is a general exact erasure law that also uses only a center and its one-toggle neighbors in the lower bound.

## Model and theorem

There are q marked binary sites. One may query any named unordered pair **once**, with its truthful reply giving both bits. Also allow distinct private reads of each site, each returning that bit. Assume the total number of available reads touching each site is at least e+1. The accepted tape set may be the whole cube (target parity), or just the center and all q single-toggle neighbors (target center versus neighbor). The adversary can erase e queries, announcing each erasure, but makes no silent errors in the adaptive theorem.

Set k to the largest integer at most q with k≡q mod 2 and binom(k,2)≤e, with 0 and 1 allowed. Then the exact adaptive number of attempts is
```
e + (q+k)/2.
```
Here binom(k,2) means binom(k,2). For q=6 this is e+3 when e=0, e+4 for 1≤e<6, e+5 for 6≤e<15, and e+6 thereafter (if feasible). The breaks are triangular because the adversary must kill **every** pair in a surviving set.

### Upper bound

Always read an unused pair of still-unknown sites if one exists. A successful pair read settles two sites. If this process stops with u sites unknown, every pair inside those u sites was physically read and erased; a successful such read would have settled its two endpoints. Hence binom(u,2)≤e and u≡q mod2, so u≤k. Use any remaining physical read touching an unresolved site until it is settled. Existence follows from the available incidence count: no successful earlier read touched a still-unknown site, and there were at most e erasures. This uses at most (q−u)/2+u successful reads and e erased attempts.

### Lower bound

Run on the true center: until a site has appeared in a successful report, flipping it gives the opposite output and agrees with everything the observer has seen. Thus all sites must eventually appear in successful reports, irrespective of the adaptive choices.

Give successful replies until the number u of unknown sites first falls to at most k. Either u=k or a two-site read skipped it and u=k−1. For the remaining sites erase every query that would settle two unknown sites; this costs at most binom(u,2)≤e because pairs are physically distinct and all remaining unknown sites belong to the same u-set. Reserve any unused erasures for the last still-unknown site, when no two-unknown query is possible. If forced to stop earlier the protocol has failed. There are at least ceil((q−u)/2) successes before the cut and at least u after it. In both cut cases this is at least (q+k)/2 successful replies, plus the e used erasures. This argument also works when k=q or k=0.

### Fixed faults, including silent lies

For t silent lies and e erasures, put h=2t+e+1. If enough private reads exist to supplement all q−1 incident pair probes to degree h at each site, the exact fixed minimum is
```
max(ceil(qh/2), qh − binom(q,2)).
```
Single-toggle witnesses force h probes incident to each site, and any opposite pair is separated by the full read-star of one changed site. Incidence counting and the cap on joint pair probes give the two terms. If h≥q−1, use the complete graph plus the necessary private reads. If h<q−1, take an h-regular circulant when qh is even: use symmetric step pairs, with the diametric step for odd h on even q. When q,h are both odd, use h−1 regular edges per vertex from symmetric circulant steps other than ±1. Add a near-perfect matching from the unused ±1 cycle and one extra edge incident to its unmatched vertex. This gives ceil(qh/2) edges.

A genuine exact span between two increasing variable positions gives both bits when their two positive toggle displacements are distinct: its four offsets from baseline are 0, +δ_j, −δ_i, δ_j−δ_i. Thus the read model has an arithmetic realization whenever the required tapes are actually realized and private reads exist. No q>2 consecutive-prime cube, or general adaptive-with-lies theorem for joint pair probes at q>2, is asserted here.

## Finite minimax replay (q=2,…,6; e=0,…,7)

```js
const checked=(()=>{function choose(q,e){let k=q;while(k>=2&&k*(k-1)/2>e)k-=2;return k}
function opt(q,E){
const pairs=[];for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)pairs.push((1<<a)|(1<<b));
const memo=new Map, all=(1<<q)-1;
function run(U,D,e){if(!U)return 0;
  let N=D;for(let j=0;j<pairs.length;j++)if((U&pairs[j])!==pairs[j])N&=~(1<<j);
  const key=[U,N,e].join();if(memo.has(key))return memo.get(key);
  let k=Infinity;for(let A=U;A;A&=A-1){let b=A&-A;k=Math.min(k,1+Math.max(run(U^b,N,e),e?run(U,N,e-1):0));}
  for(let j=0;j<pairs.length;j++){let b=pairs[j];if((U&b)!==b||(N>>j&1))continue;k=Math.min(k,1+Math.max(run(U^b,N,e),e?run(U,N|(1<<j),e-1):0));}
  memo.set(key,k);return k;
}return run(all,0,E);
}
let tests=0;for(let q=2;q<=6;q++)for(let e=0;e<=7;e++){const a=opt(q,e),b=e+(q+choose(q,e))/2;if(a!==b)throw Error(JSON.stringify({q,e,a,b}));tests++;}
return tests;})();
if(checked!==40)throw Error(checked);
console.log(checked);
```

Three archive transfers: [quartic tournament robustness](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) suggests charging physical incidence rather than the report alphabet; [the staircase power ladder](https://github.com/eliottcassidy2000/math/commit/63904d73ed3c273fe42775012d9e965f4434eb97) suggests inspecting the integer thresholds rather than an asymptotic slope; [the cyclic-triple shuffle fiber](https://github.com/eliottcassidy2000/math/commit/d1060649fc18cde951d480c5a8f62e1e398fdda3) suggests using only the changes genuinely needed for the lower bound, rather than assuming the entire cube is available.
