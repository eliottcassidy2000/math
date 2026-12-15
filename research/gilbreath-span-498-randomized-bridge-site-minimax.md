# Randomizing the fixed site bank gives a sharp minimax ladder

The [fixed site certificate census](https://github.com/eliottcassidy2000/math/blob/3fb869b2fac7addbf5b5801a6fab900dc10dabec/research/gilbreath-span-498-fixed-site-bridge-certificate-budget.md) found a unique nine-site bank for all 154 span-498 bridges to offset 302. With fewer sites, let the bridge be chosen adversarially **before** the private bank draw. Good means that the drawn bank contains a complete, sound site certificate for the bridge; there is no false positive from an incomplete bank. The largest achievable worst-case success probability is:
```
Total sites       0–4   5    6    7    8    9
Success              0  1/7  2/7  1/2  3/4  1
```
This differs from maximizing the fraction of bridges covered by one deterministic bank. Those 154 edges need not be equally likely.

## Reduce to seven certificate types

Every bank that succeeds must use the three mandatory half-offsets 79,151,220. On the remaining inventory mark A=10, B=123, shared neighbors X={43,154,175}, and the private leaf Y=58 adjacent to B. A complete certificate needs both endpoints of the relevant edge of K_(2,3) with that extra leaf. Every one of the seven edge types occurs, so a worst-case adversary may use any type. Replacing a bank that omits a mandatory site by any allowed bank containing it cannot lower any success probability.

Let k be the optional site budget. For k=2 or 3 every bank covers at most 1 or 2 of the seven types, respectively. Summing the seven success probabilities is expected covered type count, which gives upper bounds 1/7 and 2/7.

For k=4 or 5 the cap is respectively 4 or 6 types, but covering the leaf edge BY lowers that cap by one (check whether A was purchased). If every type is covered with probability at least t, the total success is ≥7t and the expectation cap is ≤4−t or 6−t. This gives t≤1/2 or t≤3/4. At k=6 simply use every site.

## Matching strategies

* k=2: choose a uniformly random edge type and buy its endpoints.
* k=3: use {A,B,x}, {B,Y,x}, or {A,x,x′}, with probabilities 4/7, 2/7, 1/7, respectively. Choose the indicated one or two shared neighbors uniformly. Each of the seven types is covered with probability 2/7.
* k=4: use {A,B,x,x′} or {A,B,Y,x} with equal probability, choosing uniformly within the indicated shared set. Every type has probability 1/2.
* k=5: use {A,B} with all three shared neighbors with probability 1/4. Otherwise use {A,B,Y} with two uniformly chosen shared neighbors. Each type has probability 3/4.

This is a finite one-round observer result for adversarially chosen certified modular bridges. If the adversary sees the bank draw first, all sub-nine guarantees drop to zero. Nothing here asserts that a bridge is attained by consecutive primes.

## Exact tiny replay

```js
const X=[2,3,4], A=0, B=1, Y=5;
const E=X.flatMap(x=>[[A,x],[B,x]]).concat([[B,Y]]);
const typeCounts=bank=>E.map(([a,b])=>Number(bank.includes(a)&&bank.includes(b)));
const pairs=X.flatMap((x,i)=>X.slice(i+1).map(y=>[x,y]));
const plans=[
 E.map(e=>[1,e]),
 [...X.map(x=>[4,[A,B,x]]),...X.map(x=>[2,[B,Y,x]]),
  ...pairs.map(x=>[1,[A,...x]])],
 [...pairs.map(x=>[1,[A,B,...x]]),...X.map(x=>[1,[A,B,Y,x]])],
 [[1,[A,B,...X]],...pairs.map(x=>[1,[A,B,Y,...x]])]
];
const result=plans.map(plan=>{
 let n=0;const out=E.map(()=>0);
 for(const [w,bank] of plan){n+=w;typeCounts(bank).forEach((v,i)=>out[i]+=w*v);}
 if(new Set(out).size!==1)throw Error("not balanced");return [out[0],n];
});
if(String(result)!=="1,7,6,21,3,6,3,4")throw Error(String(result));
for(let m=0;m<64;m++){
 const bank=[0,1,2,3,4,5].filter(i=>m>>i&1);
 const z=typeCounts(bank),n=z.reduce((s,v)=>s+v,0),leaf=z.at(-1);
 if(bank.length===2&&n>1||bank.length===3&&n>2||bank.length===4&&n+leaf>4||bank.length===5&&n+leaf>6)
   throw Error("upper bound");
}
```
