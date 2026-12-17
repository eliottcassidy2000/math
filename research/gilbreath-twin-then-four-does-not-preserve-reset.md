# The shortest possible twin continuation can still break the leading reset

For odd primes above 3, a true next-prime gap 2 cannot immediately be followed by another gap 2 (one of p,p+2,p+4 is divisible by 3). The smallest next gap is therefore 4. Even the actual consecutive-prime pattern **(2,4)** does not rescue the [complete anchored-reset induction](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-terminal-reset-not-closed-under-two-consecutive-prime-appends.md), if the past is allowed omitted primes. This sharpens the type of short-gap protection missing from the [original two-omission audit](https://github.com/eliottcassidy2000/math/blob/652f2863102277ee2542afd37fc52eabed34a6f7/research/gilbreath-leading-wall-one-omission-census-and-two-omission-reset.md); the examples concern different histories.

The prime-valued prefix

    2,3,5,7,11,17,29,53,101

has all leading heights one and right edge (101,48,24,12,6,4,2,2,1). It is complete: scanning the even drivers from the wall, each is at most 2 plus the sum of the drivers after it. Append the genuine next prime 103. The new right edge is (103,2,46,22,10,4,0,2,0,1), still with wall 1. Its driver 22 has suffix budget 18, so completeness has been lost. The next genuine prime 107 gives wall 5. Both actual gaps are well inside their respective capacity bounds (the second capacity is 88).

Among anchored prime subsequences of depth at most eight with a unit-wall history and a complete edge, this is the only such (2,4) continuation with second wall nonunit. It occurs first at depth eight; no terminal cutoff is imposed in the census. The earlier depth-seven counterexample with a gap-two first append uses 59→61→67, hence its second gap is 6, not 4.

## Exact inverse replay

The right edge for a new endpoint p is computed by repeated absolute differences. To generate every admissible new prime that keeps the wall exactly one, start at target 1 and run the gates backwards, keeping x+y and, if nonnegative, x−y. Filter for increasing primes only at the end. Every depth has finitely many branches by this exact inverse rule; no bounded prime sieve is required.

```js
const prime=p=>{if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;};
const next=p=>{for(let q=p+1;;q++)if(prime(q))return q;};
function add(e,p){let x=p, a=[];for(const d of e){a.push(x);x=Math.abs(x-d);}return [...a,x];}
function complete(e){let R=2;for(let i=e.length-2;i>0;i--){if(e[i]>R)return false;R+=e[i];}return true;}
function invert(e){let S=new Set([1]);for(let i=e.length-1;i>=0;i--){let U=new Set;for(const y of S){U.add(e[i]+y);if(e[i]>=y)U.add(e[i]-y);}S=U;}return [...S].filter(p=>p>e[0]&&prime(p));}
let B=[[[2],[2]]],hits=[],count=[];
for(let d=1;d<=8;d++){
 B=B.flatMap(([v,e])=>invert(e).map(p=>[[...v,p],add(e,p)]));count.push(B.length);
 for(const [v,e] of B)if(complete(e)){
   let p=e[0],q=next(p),r=next(q);
   if(q-p===2&&r-q===4&&add(add(e,q),r).at(-1)!==1)hits.push([d,v,q,r]);
 }
}
if(String(count)!=="1,1,1,1,3,8,28,150"||
   JSON.stringify(hits)!=="[[8,[2,3,5,7,11,17,29,53,101],103,107]]")throw Error(JSON.stringify({count,hits}));
```

The omission is in the earlier prefix, not the two displayed prime gaps. This does not use an edited residue tape as evidence against Gilbreath. It shows that even the strongest possible short-gap condition on these two actual appends cannot fill in whatever information is lost from the earlier prime history.
