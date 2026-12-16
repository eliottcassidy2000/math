# Releasing singleton sites before the last Gilbreath residue collision

The [collision-free tail law](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) releases every surviving address after the last exceptional prime. The [common-suffix partition](https://github.com/eliottcassidy2000/math/blob/689ad9418c0895dc45389413b6c16811f6d75d6e/research/gilbreath-shift-thirty-cap83-marked-clearance-223.md) gives one earlier compression. A complementary exact rule is to **pool clean singleton sites even when they have different residue suffixes**, and to release more sites as soon as their last exceptional prime is processed.

For the fixed initial unresolved set R, call a site exceptional at q if it shares a residue with an endpoint or with another member of R. Given a processing order, keep the named surviving subset only among sites exceptional at some remaining prime; store one count j for all other surviving sites. This is a conservative static rule: it does not need to infer that a particular colliding partner was already removed.

At the next prime q let a be the number of allowed start residues, and let b be the number of distinct legal buckets occupied by named survivors. A legal residue bucket is the set of sites deleted by one physical start class. Each of those b buckets is deleted in one of the a choices. The j anonymous sites occupy legal singleton buckets disjoint from one another and from every named bucket, so j choices reduce their count by one. The remaining a−b−j choices leave everything untouched. After taking that step, move to the anonymous count every still-alive named site whose last exceptional prime has just been processed. Induction proves this compressed Markov law gives *exactly* the full-mask count distribution. Neither interpolation nor independence of actual primality is used. When no named sites remain it is ordinary pure-death thinning. Suffix partitioning can still be applied to genuinely marked sites.

## The 39-site cap-83 row

At the published first row, 29 primes are exceptional. Start by processing 97, 101, 107, 127, 131, 139: **eight** addresses can already be released, leaving 31 named and one counter. The first six exceptional primes in increasing order release only four; processing in decreasing order releases none. The eight release count is optimal over all 475,020 six-prime choices, not an estimate. After eighteen increasing-order exceptions, only fourteen are still named; reverse order leaves thirty-seven. These are counts of addresses that must remain individually tracked by this static rule, not counts of reachable states.

Why can order alter the representation but not the answer? CRT makes the allowed prime residues independent. Reordering changes which sites have future collisions, but the intersection of the retained residues describes the same final survivor set. For testing a wheel where a full raw-mask DP is too large, ordering for early release is a separate computational goal from ordering for early stopping.

```js
const S=69797929287393764063439298823113n,E=[0,30,62,99,137,167,215,245,275,305,335];
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
const P=Array.from({length:2010},(_,i)=>i+2).filter(prime);
const R=Array.from({length:334},(_,i)=>i+1).filter(r=>!E.includes(r)&&
 P.filter(p=>p<=83).every(p=>(S+BigInt(2*r))%BigInt(p)!==0n));
const bad=(r,p)=>E.some(e=>(r-e)%p===0)||R.some(s=>s!==r&&(r-s)%p===0);
const Q=P.filter(p=>p>83&&R.some(r=>bad(r,p)));
const W=R.map(r=>Q.reduce((m,p,i)=>m|(bad(r,p)?1<<i:0),0));
const remaining=b=>W.filter(w=>w&~b).length;
let best=99,witness,count=0;
function choose(i,k,b,L){
 if(!k){count++;let n=remaining(b);if(n<best){best=n;witness=L;}return;}
 for(let j=i;j<=Q.length-k;j++)choose(j+1,k-1,b|1<<j,[...L,Q[j]]);
}
choose(0,6,0,[]);
if(R.length!==39||Q.length!==29||count!==475020||best!==31||
   remaining((1<<6)-1)!==35||remaining((1<<18)-1)!==14||
   remaining(((1<<18)-1)<<(29-18))!==37)throw Error("frontier");
console.log({best,witness,count});
```

The cap-83 row can be cleared at 223 by other exact calculations. This note is about compressing its distribution, not improving the complete-cover cap or finding a new consecutive-prime packet.
