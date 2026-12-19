# Anchored guard primes can leave and return during cold extensions

Use half-gaps of consecutive odd primes. The positive-depth first hit is the first leading height above one after the input row. A cold append means only that its *new apex* is at most one. It need not cool an old hot cell.

For a fixed actual prime block above 2, an anchored guard is an even modulus with residue equal to the actual start. Every omitted odd integer in the block must have a selected prime divisor. Exclude all required primes from each list of eligible divisors before optimizing: otherwise a guard could also eliminate a required site. In the examples below all prime divisors of omissions are below the start. For these examples all nonempty eligible cover families are finite, squarefree suffices, and the minimum is unique by unique factorization.

## One cold append: 30 to 42

The consecutive primes are 29,31,37,41,43,47,53. The half-gaps are (1,3,2,1,2,3); the leading heights are (1,2,1,1,1,1). The first hit stays at depth 1. Stop at 47: the omitted odd numbers are 33,35,39,45, covered most cheaply by 3 and 5. Extend to 53: 49 forces 7, which now also covers 35; 51 is already covered by 3. The new minimum drops 5. Indeed without 3, 33 and 39 force both 11 and 13. The parity factor 2 gives minima 30 and 42, not 30 and 210.

## Two consecutive cold appends: 11 leaves and returns

The consecutive primes are 6053,6067,6073,6079,6089,6091,6101,6113,6121,6131. The half-gaps are (7,3,3,5,1,5,6,4,5); leading heights are (7,4,4,2,2,0,1,0,0). Stop at 6113 and append the last two primes in order. Both new apices are zero and the positive-depth first hit stays at depth 1.

Let B={3,5,13,17,31,41,59,73}. The exact choices are:

| Endpoint | Optimal odd guards | Even modulus |
|---|---|---:|
| 6113 | B plus 11 | 399,233,187,210 |
| 6121 | B plus 7,29 | 7,367,667,000,330 |
| 6131 | B plus 11,29 | 11,577,762,429,090 |

6119=29·211 introduces 29 as the cheapest option; 29 also covers 6061=11·19·29, so 7 replaces 11 at 6083=7·11·79. The newly omitted 6127=11·557 brings back 11, which again covers 6083, making 7 dispensable. The extension makes the modulus strictly increase each time, but neither new optimal modulus is a multiple of its predecessor.

## Certificate

Factor every omitted odd value and discard ineligible primes. An uncovered value must be covered by at least one of its eligible factors. Branch on those factors and multiply the objective by the next prime, pruning once it cannot improve the best product. This is exhaustive: any feasible completion is represented by at least one branch. Every leaf certifies the required residue class at the actual start, not a density of other prime windows. The five checks below also verify primality, consecutiveness, first hit and the new apices. No claim about the leading-one conjecture follows.

```js
function factors(n) {
  const out=[];
  for(let p=2;p*p<=n;p++) if(n%p===0){
    out.push(p);
    do {n/=p} while(n%p===0);
  }
  if(n>1)out.push(n);
  return out;
}
function audit(a,b){
  const ps=[], requirements=[];
  for(let x=a;x<=b;x+=2){
    const f=factors(x);
    if(f.length===1&&f[0]===x)ps.push(x);
    else requirements.push(f);
  }
  if(ps[0]!==a||ps.at(-1)!==b)throw Error("bad endpoint");
  const pinned=new Set(ps);
  for(let i=0;i<requirements.length;i++){
    requirements[i]=requirements[i].filter(p=>!pinned.has(p));
  }
  let best=null, guards=[];
  function visit(g,m){
    if(best!==null&&m>=best)return;
    const missed=requirements.find(f=>!f.some(p=>g.includes(p)));
    if(!missed){best=m; guards=[...g].sort((x,y)=>x-y);return;}
    for(const p of missed)visit([...g,p],m*BigInt(p));
  }
  visit([],2n);
  let w=ps.slice(1).map((p,i)=>(p-ps[i])/2), heights=[];
  while(w.length){heights.push(w[0]);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}
  return [String(best),guards,heights.findIndex((x,i)=>i>0&&x>1),heights.at(-1)];
}
const cases=[
  [29,47,["30",[3,5],1,1]],
  [29,53,["42",[3,7],1,1]],
  [6053,6113,["399233187210",[3,5,11,13,17,31,41,59,73],1,1]],
  [6053,6121,["7367667000330",[3,5,7,13,17,29,31,41,59,73],1,0]],
  [6053,6131,["11577762429090",[3,5,11,13,17,29,31,41,59,73],1,0]]
];
for(const [a,b,want] of cases){
  const got=audit(a,b);
  if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify({a,b,want,got}));
}
```

Related: [cold append and free vs anchored guards](gilbreath-cold-append-exact-free-and-anchored-guard-changes.md). In an anchored cover the constraints grow monotonically; the optimizing guard set need not. In particular, a single current optimum is insufficient as a state for exact reoptimization under append.
