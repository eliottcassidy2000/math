# Simultaneous shift and prime losses in the six-chunk profile

Extend [the exact shift-erasure game](https://github.com/eliottcassidy2000/math/blob/ac82cce8c8387c93d78372b7f465f1df72ba6723/research/gilbreath-six-chunk-adaptive-shift-erasures.md) by letting an adversary remove up to f **global prime labels** before probing, and erase up to e **whole shifts** during probing. Shift erasures are flagged. The identities of missing prime labels are *not* revealed; on an intact shift one halts on an enabled proper prime veto, or receives a negative report. A shift cannot be reread. The target remains the fixed 62 words from the 576-word profile.

At ceiling 149, one loss of each kind takes **9 fixed or 7 adaptive shifts**; two losses of each kind are impossible even if all shifts are read, though either type alone is tolerable. At ceiling 12037, three of each cost **13 fixed or 10 adaptive shifts**. Uncapped, three of each cost **8 fixed or 7 adaptive**; unlike with shift loss alone, this is one more than the clean optimum plus the number of shift erasures.

## Feasibility thresholds and exact budgets

These are the least prime ceilings for tolerating the two budgets if any number of the sixteen shifts can be read.

| Shift erasures e | f=0 | f=1 | f=2 | f=3 |
|---:|---:|---:|---:|---:|
| 0 | 19 | 31 | 73 | 79 |
| 1 | 31 | 73 | 101 | 503 |
| 2 | 73 | 101 | 503 | 593 |
| 3 | 101 | 149 | 593 | 12037 |

Each entry below is fixed/adaptive; within each cell the four values run over f=0,1,2,3. A dash is impossible. The f=0 rows recover the earlier shift-only scan.

| Ceiling | e=0 | e=1 | e=2 | e=3 |
|---:|---|---|---|---|
| 31 | 6/6, 12/12, –, – | 10/8, –, –, – | –, –, –, – | –, –, –, – |
| 73 | 4/4, 7/7, 10/10, – | 8/6, 11/9, –, – | 10/7, –, –, – | –, –, –, – |
| 79 | 4/4, 7/7, 10/10, 15/15 | 7/6, 10/9, –, – | 10/7, –, –, – | –, –, –, – |
| 101 | 4/4, 6/6, 9/9, 12/12 | 7/6, 9/8, 13/11, – | 9/7, 14/10, –, – | 14/8, –, –, – |
| 149 | 4/4, 6/6, 8/8, 11/11 | 6/5, 9/7, 12/10, – | 9/7, 12/9, –, – | 12/8, 16/10, –, – |
| 503 | 3/3, 5/5, 6/6, 8/8 | 5/5, 7/6, 9/8, 11/10 | 7/6, 9/7, 11/9, – | 9/7, 12/9, –, – |
| 593 | 3/3, 4/4, 6/6, 8/8 | 5/5, 7/6, 9/8, 11/9 | 7/6, 9/7, 11/9, 14/11 | 9/7, 11/9, 14/11, – |
| 5209 | 2/2, 4/4, 5/5, 6/6 | 4/4, 6/5, 7/6, 9/8 | 6/5, 7/6, 9/8, 11/9 | 8/6, 9/8, 11/9, – |
| 12037 | 2/2, 4/4, 5/5, 6/6 | 4/4, 6/5, 7/6, 8/7 | 6/5, 7/6, 8/7, 10/8 | 7/6, 9/7, 11/9, 13/10 |
| uncapped | 2/2, 2/2, 3/3, 3/3 | 4/3, 4/3, 4/4, 5/5 | 5/4, 5/4, 6/6, 6/6 | 6/5, 6/5, 8/7, 8/7 |

## Why the hidden erasures introduce no enormous state space

For an intact-negative shift set N, define Q(N) as the minimum over the 62 words of the cardinality of its union of distinct allowed prime labels over N. A negative transcript is consistent with at least one word and one globally missing set of at most f primes **iff Q(N)≤f**. In the forward implication every marked prime on those shifts must be missing; in the reverse implication remove precisely that word's union of primes. Thus the stopping predicate Q(N)>f is exact. No additional set of possible prime flags needs to be tracked: the union test enforces that the same names are missing everywhere.

For a static set U, minimize Q over deleting up to e shifts from U, then test >f. For adaptation the state retains just N, unread shifts V, and remaining budgets b,e. Choose i in V; both the intact-negative child (N+i,V−i,b−1,e) and, if e>0, the erased child (N,V−i,b−1,e−1) must succeed. A positive ends the game. The negative child can be certified impossible as soon as Q>f. An adversary allowed to use all remaining shift erasures gives the clean-budget necessary condition that some ≤b−e unread shifts can complete N to Q>f; this supplies a safe pruning test. The exact ceiling for feasibility is the largest, over the word and the e lost shifts, of the (f+1)-st smallest prime still available at that word. This explains why static and adaptive share the same feasibility threshold despite different read costs.

There is a small lower certificate for the extra adaptive read. If the clean minimum is k and no (k−1)-set has more than e completions to a clean k-set, then k+e reads cannot suffice. Accept k−1 intact negative reports first. Of the remaining queries, erase every completion; at the first noncompletion accept it as negative and erase all remaining queries. If all e erasures have already been spent, a further completion is impossible by the assumed codegree bound. For the uncapped f=2 family, there are 13 good triples and every pair has at most 3 completions. For f=3 there are just 3 triples and every pair has at most 2 completions. Hence the table's extra read for (e,f)=(3,2),(2,3),(3,3) has a short structural lower bound.

The equality between uncapped f=0 and f=1 is pointwise, not merely equality of optima. Across the 992 marked integers the counts by number of distinct proper prime divisors are 205, 0, 398, 278, 104, 7 for zero through five. A single intact veto shift therefore never has exactly one available divisor before prime losses.

## Replay

Use E,H,P from the [factor-generation prefix](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md). The threshold table above is obtained directly from Q's prime-rank variant, before counting read budgets.
```js
const F=E.map(n=>H.map(h=>{let x=n+h,a=[];for(const p of P){if(p*p>x)break;if(x%p===0){a.push(p);do{x/=p;}while(x%p===0);}}if(x>1&&x<n+h)a.push(x);return a;}));
function run(cap){
 const Pc=new Uint8Array(65536);Pc.fill(5);Pc[0]=0; const pc=new Uint8Array(65536);for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
 for(const row of F){
  const P=[...new Set(row.flat().filter(p=>p<=cap))];const map=new Map(P.map((x,i)=>[x,1n<<BigInt(i)]));const B=row.map(rr=>rr.reduce((s,p)=>s|(map.get(p)||0n),0n));const U=[0n];
  for(let i=1;i<65536;i++){const v=i&-i,u=U[i^v]|B[31-Math.clz32(v)];U[i]=u;if(Pc[i]){let c=0;for(let j=u;j&&c<Pc[i];j&=j-1n)c++;Pc[i]=c;}}}
 const res=[];
 for(let e=0;e<=3;e++){const lim=Array.from(Pc); let z=0;for(let j=0;j<e;j++)for(let u=65535;u>0;u--)for(let w=u;w;w&=w-1)lim[u]=Math.min(lim[u],lim[u^(w&-w)]);const R=[];
 for(let f=0;f<=3;f++){
 let fix=Infinity,fw=0;for(let u=1;u<65536;u++)if(lim[u]>f&&pc[u]<fix){fix=pc[u];fw=u;}
 if(!Number.isFinite(fix)){R.push({fix:null,ad:null});continue;}
 const memo=new Map(),clean=new Map();
 function cl(N,V,b){if(Pc[N]>f)return true;if(b===0||Pc[V|N]<=f)return false;if(b===1){for(let w=V;w;w&=w-1)if(Pc[N|(w&-w)]>f)return true;return false;}
 const key=[N,V,b].join();if(clean.has(key))return clean.get(key);
 for(let w=V;w;w&=w-1){const a=w&-w;if(cl(N|a,V^a,b-1)){clean.set(key,true);return true;}}clean.set(key,false);return false;}
 function ok(N,V,b,e){if(Pc[N]>f)return true;if(b<=e||!cl(N,V,b-e))return false;if(!e)return true;const key=[N,V,b,e].join();if(memo.has(key))return memo.get(key);
 for(let w=V;w;w&=w-1){const a=w&-w;if(ok(N|a,V^a,b-1,e)&&ok(N,V^a,b-1,e-1)){memo.set(key,true);return true;}}
 memo.set(key,false);return false;}
 let ad=0;while(ad<=fix&&!ok(0,65535,ad,e))ad++;let choices=[];for(let i=0;i<16;i++){const w=1<<i;if(ok(w,65535^w,ad-1,e)&&(!e||ok(0,65535^w,ad-1,e-1)))choices.push(H[i]);}
 R.push({fix,ad,fw:H.filter((_,i)=>fw>>i&1),roots:choices});
 }res.push(R);}
 return {cap,res};
}
const want=[[31,[[[6,6],[12,12],[null,null],[null,null]],[[10,8],[null,null],[null,null],[null,null]],[[null,null],[null,null],[null,null],[null,null]],[[null,null],[null,null],[null,null],[null,null]]]],[73,[[[4,4],[7,7],[10,10],[null,null]],[[8,6],[11,9],[null,null],[null,null]],[[10,7],[null,null],[null,null],[null,null]],[[null,null],[null,null],[null,null],[null,null]]]],[79,[[[4,4],[7,7],[10,10],[15,15]],[[7,6],[10,9],[null,null],[null,null]],[[10,7],[null,null],[null,null],[null,null]],[[null,null],[null,null],[null,null],[null,null]]]],[149,[[[4,4],[6,6],[8,8],[11,11]],[[6,5],[9,7],[12,10],[null,null]],[[9,7],[12,9],[null,null],[null,null]],[[12,8],[16,10],[null,null],[null,null]]]],[5209,[[[2,2],[4,4],[5,5],[6,6]],[[4,4],[6,5],[7,6],[9,8]],[[6,5],[7,6],[9,8],[11,9]],[[8,6],[9,8],[11,9],[null,null]]]],[null,[[[2,2],[2,2],[3,3],[3,3]],[[4,3],[4,3],[4,4],[5,5]],[[5,4],[5,4],[6,6],[6,6]],[[6,5],[6,5],[8,7],[8,7]]]],[101,[[[4,4],[6,6],[9,9],[12,12]],[[7,6],[9,8],[13,11],[null,null]],[[9,7],[14,10],[null,null],[null,null]],[[14,8],[null,null],[null,null],[null,null]]]],[503,[[[3,3],[5,5],[6,6],[8,8]],[[5,5],[7,6],[9,8],[11,10]],[[7,6],[9,7],[11,9],[null,null]],[[9,7],[12,9],[null,null],[null,null]]]],[593,[[[3,3],[4,4],[6,6],[8,8]],[[5,5],[7,6],[9,8],[11,9]],[[7,6],[9,7],[11,9],[14,11]],[[9,7],[11,9],[14,11],[null,null]]]],[12037,[[[2,2],[4,4],[5,5],[6,6]],[[4,4],[6,5],[7,6],[8,7]],[[6,5],[7,6],[8,7],[10,8]],[[7,6],[9,7],[11,9],[13,10]]]]];
for(const [cap,z] of want){
 const y=run(cap===null?Infinity:cap).res.map(row=>row.map(v=>[v.fix,v.ad]));
 if(JSON.stringify(y)!==JSON.stringify(z))throw Error("joint replay");
}
```
Archive lenses: [the absorbing midpoint clock](https://github.com/eliottcassidy2000/math/commit/6689df31fa2c80fa6543011d510dc98bfc83e853) keeps first-hit state distinct from an endpoint count; [adaptive weighted CRT](https://github.com/eliottcassidy2000/math/commit/2c3d749d3bddc67812aece09648598976d77bb60) explains the separate accounting of flagged erasures; [mixed rank-nine registers](https://github.com/eliottcassidy2000/math/commit/85c49da6043d16e33688d5983bf0ac1a6494879b) illustrate why two intersection registers are not recovered from separate optima. No infinite prime wall is claimed.

## Least ceiling for the uncapped-optimal seven-read strategy

For e=f=3, **179902501** is the least ceiling allowing seven adaptive shift reads. At that ceiling the possible first shifts of seven-read strategies are exactly {68,144,270}; the best static budget there is 9. The previous useful prime ceiling 178529537 has adaptive optimum 8, so monotonicity of proper-veto availability proves minimality. Replay as below with e=f fixed at 3; binary-search the sorted distinct labels in F, or run the two consecutive ceilings and check that the factor list contains no label between. The absolute least feasible ceiling 12037 is different: it needs 10 adaptive shifts.

## Full uncapped feasibility beyond three erasures

With all useful primes available, the minimum number of distinct surviving labels after e shift erasures is 24, 20, 17, 14, 12, 9, 7, 4, 2, 0 for e=0,…,9, then zero. Subtract one from each positive entry to get the exact maximum number of simultaneous hidden prime losses; a zero means the profile is not even protected from e shift losses alone. The first three positive minima are attained at the starts 27934258619, 60298638779, 60298638779, respectively. After nine erased shifts, for example, start 31141365179 has no proper veto in the remaining shifts. This is found by the same union DP: initialize the cap on Pc to 60 instead of 5 and minimize Pc[S] over all subsets of size 16−e. No adaptive strategy can overcome a pair of erasure masks that wipes out every available veto, and reading all shifts suffices otherwise.
