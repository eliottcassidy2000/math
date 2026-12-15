# Pooled interval reports separate localization from decision

On the five bands of the [mod-192 fixture](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md), a probe is membership in a contiguous interval, with repeats. The two tasks are distinguishing alternating verdicts and identifying the exact band. A false bit counts as one lie. The exact minimax costs for e = 0,...,10 are:

- Decision: 2,4,7,9,12,14,17,19,22,24,27.
- Location: 3,6,9,12,15,18,21,24,27,30,33.

Hadamard independently finds the decision pattern through twelve lies. The newly computed comparison is that the pooled menu saves on decision while *not* saving on localization versus the physical menu at these budgets. These are finite computations, not a proof of the apparent all-budget formulas.

## Replay

The state c_i is one plus the remaining lies for band i, or zero if eliminated. A reply spends one unit from every band not compatible with it. Once all surviving labels agree (by the chosen task), the strategy ends. The two-largest opposing capacities give a valid pruning rule: an adversary keeping just two possible states can spend one capacity per informative answer until the two budgets together have been consumed. All interval masks are included up to complement.

```js
const q=[1,3,7,15,2,6,14,4,12,8];
for(let e=0;e<=10;e++) {
  const row=[];
  for (const locate of [false,true]) {
    const memo=new Map();
    function f(c,d) {
      const s=c.map((x,i)=>[x,i]).filter(p=>p[0]>0).sort((a,b)=>b[0]-a[0]);
      const b=s.find(p=>locate?p[1]!==s[0][1]:(p[1]%2)!==(s[0][1]%2));
      if(!b)return true;
      if(d<s[0][0]+b[0]-1)return false;
      const k=c.join(",")+":"+d;
      if(memo.has(k))return memo.get(k);
      const ok=q.some(m=>[m,m^31].every(p=>f(c.map((x,i)=>Math.max(0,x-1+((p>>i)&1))),d-1)));
      memo.set(k,ok);
      return ok;
    }
    let d=2*e+1;
    while(!f(Array(5).fill(e+1),d))d++;
    row.push(d);
  }
  console.log(e,row);
}
```
