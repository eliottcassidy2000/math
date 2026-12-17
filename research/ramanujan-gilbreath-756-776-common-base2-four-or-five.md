# Hulls 756 and 776: four shared base-2 probes, or five for the earliest stop

Replaying the through-199 sieve gives 343 and 446 survivors, as in the [late trial-factor bank](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md). That predicate needs a placement-specific read at 266. Switching only the terminal predicate to a strong base-2 compositeness test gives **110 optimal four-site banks using only sites required in both hulls**. Of these, just two finish by offset 212: {2,14,30,212} and {6,14,180,212}. No three sites suffice. The earliest possible last offset is 30, at the cost of reading all five sites {0,2,6,14,30}. No bank finishing before 30 can work: the 756 survivor 308633331269357 passes all the shared tests below 30.

This does not improve the bank if actual factors through 739 are required, and strong witnesses cannot be used as cover guards (they need not give a residue class). The [different seven-hull audit](https://github.com/eliottcassidy2000/math/blob/6271807d3d2e9fbbfb790dfc1860b7eee7a4cb76/research/gilbreath-seven-hulls-499-wheel-optimal-terminal-offset-bank.md) finds four terminal probes through 30 after a deeper sieve through 499. For the 199 sieve the two-hull tradeoff rules this out for shared probes.

Replay with `H` from the 756/776 note, the packed `run` from https://github.com/eliottcassidy2000/math/blob/cb6978aac860798c3fbe1f59e8e8c53e9f0c5ccb/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md and `fail` from https://github.com/eliottcassidy2000/math/blob/54f615b8f85df609a264e20b4581115081b25344/research/ramanujan-gilbreath-early-composite-probes-three-free-tails.md .

```js
const R=H.map(t=>run(t,10n**15n,199,37).left);
if(R[0].length!==343||R[1].length!==446)throw Error("survivor counts");
const O=H[0].filter(d=>H[1].includes(d));
const hits=R.flatMap(A=>A.map(n=>O.reduce((m,d,j)=>fail(BigInt(n)+BigInt(d))?m|1<<j:m,0)));
const covers=m=>hits.every(x=>x&m);
const choose=(k,m=0,j=0,a=[],ans=[])=>{
 if(!k){if(covers(m))ans.push(a);return ans;}
 for(let i=j;i<=O.length-k;i++)choose(k-1,m|1<<i,i+1,[...a,O[i]],ans);
 return ans;
};
const X=choose(4);
if(choose(3).length||X.length!==110||JSON.stringify(X.filter(a=>a.at(-1)<=212))!=="[[2,14,30,212],[6,14,180,212]]")throw Error("four-probe frontier");
const imax=O.indexOf(30),full=(1<<(imax+1))-1;
if(covers((1<<imax)-1)||!covers(full))throw Error("first horizon");
for(let j=0;j<=imax;j++)if(covers(full^(1<<j)))throw Error("not unique");
```
