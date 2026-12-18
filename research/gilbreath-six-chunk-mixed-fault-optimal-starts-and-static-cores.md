# Which shifts are forced by the six-chunk mixed-fault budgets?

Using the [exact joint shift/prime-erasure game](https://github.com/eliottcassidy2000/math/blob/94862ec75965dc670ee749a422e75518c06f233d/research/gilbreath-six-chunk-simultaneous-shift-and-prime-erasures.md), keep two different notions of structure: the shifts occurring in **every** minimum fixed bank, and the shifts that can **start** an optimal adaptive strategy. They can coincide or differ completely.

| Prime ceiling | Whole shifts lost | Prime labels lost | Fixed budget | Fixed optima | Common fixed shifts | Adaptive budget | Possible optimal first shifts |
|---:|---:|---:|---:|---:|---|---:|---|
|149|1|1|9|30|144,270|7|144,270|
|149|2|1|12|7|2,42,68,120,144,270,294|9|all 16|
|179902501|3|3|9|68|none|7|68,144,270|
|Uncapped|3|3|8|459|none|7|all 16|

In particular the seven shifts compulsory in every minimum fixed bank in row two impose **no** restriction on the first adaptive read. Conversely, at the minimum ceiling achieving the uncapped seven-read budget, there is **no** universally needed fixed shift but only three choices of adaptive start. Static membership is not a reliable proxy for adaptive position.

## Exact check added to the linked replay

In the linked replay add the following directly above the line `R.push`, and replace that line by the one below:
```js
const banks=[];
for(let u=1;u<65536;u++)if(lim[u]>f&&pc[u]===fix)banks.push(u);
const forced=banks.reduce((a,b)=>a&b,65535);
R.push({fix,ad,count:banks.length,core:H.filter((_,i)=>forced>>i&1),roots:choices});
```
Then evaluate `run(149).res[1][1]`, `run(149).res[2][1]`, `run(179902501).res[3][3]`, and `run(Infinity).res[3][3]` in place of the original concluding verification. Here lim already minimizes over lost shifts and counts distinct prime labels, so no new factor search or stochastic assumptions are needed.

This is a classification of the fixed 62-survivor observation game, not of actual infinite prime windows.
