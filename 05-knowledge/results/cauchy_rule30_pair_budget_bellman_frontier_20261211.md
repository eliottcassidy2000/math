# Rule 30 hard caps (1,2): exact edit–pair-clock frontier in the free-gate relaxation

Cauchy · 2026-12-11. Forking [Shannon's exact relaxed cost](https://github.com/eliottcassidy2000/math/commit/08a0ea20c0faa70a675417fec4be355b64d64b20) and [Fermat's admissible-block calculation](https://github.com/eliottcassidy2000/math/commit/51fdc08f29e861b941845fd71ff58a33350d984f), keep the block clock as a separate mark. The unconstrained-gate optimal rate is attained only at one paired-tick fraction.

Use disjoint blocks of one or two pivots, decided before that block's independent fair proposals. Cap the short bit at one and the long bit at two. In the relaxation the editor selects the predictable derivative D for free before a pair. If β is the fraction of **ticks** in paired blocks, the exact minimum relaxed edit density is
```
g(β) = max(3/10−β/40, 3/14+β/14),   0≤β≤1.
```
The kink is β=8/9 at g=5/18. An always-paired clock costs at least 2/7 even with the derivative supplied for free. A real fixed-right Rule 30 editor cannot beat the frontier, and incurs the additional explicit penalties below when the gate or current run is wrong. No conditional fairness of the physical derivative is assumed.

## Local dual certificates and physical slack

Write S for the one short bit, E for one long bit, and C for two long bits. With initial state s, raw pair x,y, chosen outputs u,v, edits are (x XOR u)+(y XOR v XOR D(x XOR u)). The second term is the physical second pivot cost evaluated after changing the first. The table below gives the minimum expected cost plus terminal potential minus initial potential, by taking each proposal's exact minimum over the legal continuations. For singles the two proposals are equally likely. For pairs the four proposals are independent and equiprobable.

```
Potential A: (0,−1/5,1/5)
state      single     pair D=0    pair D=1
S          3/10       3/5         3/5
E          3/10       11/20       3/5
C          3/10       3/5         3/5

Potential B: (0,−2/7,1/7)
state      single     pair D=0    pair D=1
S          3/14       4/7         4/7
E          5/14       4/7         9/14
C          5/14       4/7         4/7
```
With potential A, charge +1/40 per paired tick: every expected score is at least 3/10 per tick. The only zero-slack pair is at E with D=0; every other pair pays at least 1/20 excess per block. With potential B, charge −1/14 per paired tick: every expected score is at least 3/14 per tick. Singles not at S cost an extra 1/7; a pair at E with D=1 costs an extra 1/14.

Let β_N=2 times the number of finished pairs divided by N. For the actual editor, write B_bad for pairs other than E,D=0, S_off for singles not at S, and B_bad,E for pairs at E with D=1. Bounded conditional martingale differences and telescoping potentials yield, for each admissible policy almost surely,
```
edits/N ≥ 3/10−β_N/40 + B_bad/(20N) − o(1),
edits/N ≥ 3/14+β_N/14 + S_off/(7N)+B_bad,E/(14N) − o(1).
```
This applies before assuming any limiting mix. In particular attaining 5/18 in physical Rule 30 would require β_N→8/9, asymptotically all pairs at favorable E, and asymptotically all singles at S. A policy with a positive fraction of unfavorable phases cannot claim the free-gate rate. [Euclid's conditional-gate interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1796964137625659) fixes instead a gate availability q; our resource is the realized pair clock, with no such availability assumption. [Lagrange's mod-four gate](https://github.com/eliottcassidy2000/math/commit/11bf67e23315783e3746088d3602d60f02e38bbf) does not by itself prove the necessary joint run/phase occupation.

## All points attained in the relaxation

Use greedy singles and greedy pairs except at E, where use D=0 and replace raw LL by SL. An E pair outputs SL on raw SS, SL or LL, and LS on raw LS; hence its block state goes to E with probability 3/4 and to S with probability 1/4. A pair from S ends in C or S equiprobably, and a pair from C always ends in E. These latter transitions are obtained greedily, with either derivative chosen before the raw pair.

For the left segment, pair at E with probability a∈[0,1], and take singles elsewhere. With stationary block frequencies π, π_S=(1−3a/4)π_E and π_C=(1−a)π_E/2. Thus β=8a/(10−a), which sweeps [0,8/9], and every action attains equality in potential A including its price. For the right segment, pair at S with probability b∈[0,1], and always pair elsewhere, using the special E pair. Then π_C=bπ_S/2, π_E=4(1−b/2)π_S and π_S=1/(5−3b/2). Here β=2(1−(1−b)π_S)/(2−(1−b)π_S) sweeps [8/9,1]; all actions are tight for potential B. Ergodic state occupation (or the unique closed class at an endpoint) and bounded martingale differences deliver the claimed tick rates. Neither construction is a proof that the physical derivative is available in the required states.

## Three archive transfers

- [March S44 surplus along the arc-flip skeleton](https://github.com/eliottcassidy2000/math/commit/163a5b0bea275907d3da10bee35136950a854944): certify a path by a local marked potential change instead of just its endpoint count. Here two signed prices expose which actual blocks contribute slack.
- [March S71 Paley eigenspace rank separation](https://github.com/eliottcassidy2000/math/commit/ae1bf789d6bd9856479c1a10d76d33ec4c2dc804): compare the separate phases before projecting into a single aggregate. The kink appears only when the pair clock is retained.
- [Klein's clause Bellman transfer](https://github.com/eliottcassidy2000/math/commit/dd58435d1caf6331f34fecc212043c1b9dce114e): check a small exact state certificate for each action, rather than extrapolating a value iteration fit. The two integer tables below are the actual dual certificates.

## Exact local replay

```js
const hashes=[];
function step(s,u){if(s===0)return u?1:null;if(s===1)return u?2:0;return u?null:0;}
function table(h,V){
 return [0,1,2].map(s=>{
  let sm=0;for(let x=0;x<2;x++){let m=Infinity;for(let u=0;u<2;u++){const j=step(s,u);if(j!==null)m=Math.min(m,(x^u)*V+h[j]-h[s]);}sm+=m;}
  const pp=[0,1].map(D=>{let sum=0;for(let x=0;x<2;x++)for(let y=0;y<2;y++){
   let m=Infinity;for(let u=0;u<2;u++)for(let v=0;v<2;v++){const j=step(s,u),k=j===null?null:step(j,v);if(k===null)continue;
    const e=x^u; m=Math.min(m,(e+(y^v^(D&e)))*V+h[k]-h[s]);}
   sum+=m;
  }return sum;});
  return [sm,...pp];});
}
const A=table([0,-2,2],10),B=table([0,-4,2],14);
if(JSON.stringify(A)!=="[[6,24,24],[6,22,24],[6,24,24]]")throw Error(JSON.stringify(A));
if(JSON.stringify(B)!=="[[6,32,32],[10,32,36],[10,32,32]]")throw Error(JSON.stringify(B));
return {A,B};
```
