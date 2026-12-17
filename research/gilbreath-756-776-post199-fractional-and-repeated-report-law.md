# Fractional and repeated-report law for the two post-199 Gilbreath hulls

Keep the [same two survivor lists and the same 211–739 divisibility tests](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md). There are 343 and 446 starts after the full sieve through 199. Their **exact fractional late-address costs** are 15 on hull 756, 191/13 on hull 776, and **56/3** jointly. In particular, the joint gap between [18 disjoint witnesses and the 19-address cover](https://github.com/eliottcassidy2000/math/blob/85fc53eb6419319c60706db2fee9e00831079414/research/gilbreath-756-776-late-offset-packing-gap-five-survivors.md) is split into a fractional improvement of 2/3 and an integer improvement of 1/3. The five-mask block alone has fractional cost 7/3 (dual weights 1,2,1,2,1 divided by 3), so supplementing its dual by the sixteen disjoint independent requirements gives only 55/3. It does not account for the full fractional improvement.

A separate consequence is the **exact repeated-report budget** for every required distance d≥1 on the joint lists:
```
g(d) = ceil(56d/3) + [d ≡ 3 mod 6].
```
This assigns a nonnegative integer multiplicity to each fixed wanted offset, and reads it that many times. Every survivor must give at least d composite reports before faults, since the competing explanation gives all prime reports. With e wrong reports and s flagged erasures, d=2e+s+1. Thus one erasure costs 38, one wrong report costs 57, and both cost 75. Repeating a test is meaningful in the model only for faults on individual *reports*; it does not protect against losing the physical address or using a wrong trial-factor routine.

## Why an extra report reappears every six distances

The primal certificate places nonnegative weight on addresses, with at least unit weight in every survivor mask. The dual certificate places nonnegative weight on actual survivor masks, with total weight at each address at most one. Double counting proves the bound without needing to trust a linear-programming solver. Since the costs agree, both are exact. On hull 756 the replay also gives integer banks for distances two and three at costs 30 and 45, so the fractional lower bound 15d is attained for every d≥2 by concatenation. On hull 776 the denominator 13 is sufficient by the exhibited fractional weights; cost 191d/13 is therefore attained when 13 divides d.

For the joint problem, suppose a bank achieves the exact unrounded cost 56d/3. Every survivor with positive dual weight must have total multiplicity exactly d, and every address with dual load below one has multiplicity zero. In particular x₇₅₆=0. Write t=x₂. The displayed tight masks give the following through successive substitutions:
```
{2,540}, {540,776}:                  x540=d−t, x776=t
{2,722,776}, {510,722}:              x722=d−2t, x510=2t
{510,572,776}, {180,572}:            x572=d−3t, x180=3t
{722,726}, {164,180,726}:            x726=2t, x164=d−5t
{2,14,164}, {14,216}:                x14=4t, x216=d−4t
{164,216,572,756}:                   (d−5t)+(d−4t)+(d−3t)=d
```
Thus t=d/6. When d≡3 mod 6 the objective is integral but this necessary address count is not. Therefore the fractional bound needs one extra report. For every residue class modulo six, explicit banks below attain the corresponding bound at d=1,…,6; adding a distance-six bank increases cost by exactly 112. This proves the entire formula. The obstruction is an equality among named reports, not a disjoint-packing bound; compare the atlas distinction between [joint compatibility and marginal budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md).

## Exact replay

Append this to the [post-199 census](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md), where H gives the two local address sets, U their union, A the marked lists with local masks, and B the corresponding common-address masks. All certificate comparisons use integer numerators. These finite arithmetic audits neither transfer to [all CRT phases](https://github.com/eliottcassidy2000/math/blob/381dd7877d146fd16693fdad22e6e06dedb47ac9/research/gilbreath-hulls-756-776-terminal-bank-no-crt-transfer.md) nor resolve the Gilbreath leading-one problem.
```js
const certificates=[{"qp":5,"qd":2,"pr":[[0,5],[6,5],[14,4],[30,5],[152,5],[164,1],[180,2],[212,5],[216,1],[240,3],[246,1],[516,5],[524,5],[540,5],[572,3],[576,4],[584,5],[600,1],[722,3],[726,2],[734,5]],"du":[[[152],2],[[734],2],[[30],2],[[584],2],[[0],2],[[6],2],[[524],2],[[722,726],2],[[576,600],1],[[14,216],1],[[156,212],1],[[224,540],2],[[246,576],1],[[2,516],2],[[180,572],1],[[14,164,750],1],[[180,240,750],1],[[212,510,756],1],[[164,216,572,756],1],[[156,240,246,600],1]]},{"qp":13,"qd":13,"pr":[[0,13],[2,6],[6,6],[14,12],[30,1],[152,13],[156,5],[180,6],[212,1],[216,1],[224,13],[266,13],[510,6],[512,6],[516,13],[524,7],[540,11],[572,5],[584,7],[600,8],[722,7],[726,3],[734,13],[750,13],[776,2]],"du":[[[734],13],[[750],13],[[266],13],[[152],13],[[516],13],[[0],13],[[224],13],[[540,776],13],[[572,600],3],[[14,212],5],[[14,216],8],[[510,524],11],[[6,722],13],[[510,584],1],[[2,576,584],12],[[156,572,726],8],[[156,240,600],5],[[30,180,512],13],[[164,212,524,572],2],[[2,164,212,510],1],[[164,212,216,600,726],5]]},{"qp":6,"qd":6,"pr":[[0,6],[2,1],[6,6],[14,4],[30,6],[152,6],[156,1],[164,1],[180,3],[212,5],[216,2],[224,6],[246,3],[266,6],[510,2],[516,6],[524,6],[540,5],[572,3],[576,3],[584,6],[600,6],[722,4],[726,2],[734,6],[750,6],[776,1]],"du":[[[152],6],[[734],6],[[30],6],[[584],6],[[0],6],[[6],6],[[524],6],[[750],6],[[266],6],[[516],6],[[224],6],[[722,726],2],[[2,540],4],[[14,216],5],[[156,212],6],[[246,576],6],[[180,572],2],[[540,776],2],[[512,600],6],[[510,722],3],[[164,180,726],4],[[2,722,776],1],[[2,14,164],1],[[510,572,776],3],[[164,216,572,756],1]]}];
const banks={"1":[[0,1],[6,1],[14,1],[30,1],[152,1],[212,1],[224,1],[246,1],[266,1],[516,1],[524,1],[540,1],[572,1],[584,1],[600,1],[722,1],[726,1],[734,1],[750,1]],"2":[[0,2],[6,2],[14,1],[30,2],[152,2],[164,1],[180,1],[212,2],[216,1],[224,2],[246,1],[266,2],[516,2],[524,2],[540,2],[572,2],[576,1],[584,2],[600,2],[722,2],[734,2],[750,2]],"3":[[0,3],[6,3],[14,2],[30,3],[152,3],[156,1],[164,1],[180,1],[212,2],[216,1],[224,3],[246,2],[266,3],[510,1],[512,1],[516,3],[524,3],[540,3],[572,2],[576,1],[584,3],[600,2],[722,2],[726,1],[734,3],[750,3],[776,1]],"4":[[0,4],[6,4],[14,3],[30,4],[152,4],[156,1],[164,1],[180,2],[212,3],[216,1],[224,4],[246,2],[266,4],[510,1],[516,4],[524,4],[540,4],[572,2],[576,2],[584,4],[600,4],[722,3],[726,1],[734,4],[750,4],[776,1]],"5":[[0,5],[6,5],[14,4],[30,5],[152,5],[164,1],[180,2],[212,5],[216,1],[224,5],[246,3],[266,5],[510,1],[516,5],[524,5],[540,5],[572,3],[576,2],[584,5],[600,5],[722,4],[726,2],[734,5],[750,5],[776,1]],"6":[[0,6],[2,1],[6,6],[14,4],[30,6],[152,6],[156,1],[164,1],[180,3],[212,5],[216,2],[224,6],[246,3],[266,6],[510,2],[516,6],[524,6],[540,5],[572,3],[576,3],[584,6],[600,6],[722,4],[726,2],[734,6],[750,6],[776,1]]};
const solo756={"2":[[0,2],[6,2],[14,1],[30,2],[152,2],[180,1],[212,2],[216,1],[246,1],[516,2],[524,2],[540,2],[572,1],[576,1],[584,2],[600,1],[726,2],[734,2],[750,1]],"3":[[0,3],[6,3],[14,2],[30,3],[152,3],[180,1],[212,3],[216,1],[240,1],[246,1],[516,3],[524,3],[540,3],[572,2],[576,2],[584,3],[600,1],[722,1],[726,2],[734,3],[750,1]]};
const jobs2=[[H[0],A[0].map(z=>z[1])],[H[1],A[1].map(z=>z[1])],[U,B.flat()]];
const sum=(w)=>w.reduce((a,[_,b])=>a+b,0);
const has=(m,u,x)=>Boolean(m&(1<<u.indexOf(x)));
function verifyBank(u,M,W,d){for(const m of M)if(W.reduce((v,[x,c])=>v+(has(m,u,x)?c:0),0)<d)throw Error("uncovered");}
for(let j=0;j<3;j++){
 const [u,M]=jobs2[j],[num,den]=[[15,1],[191,13],[56,3]][j],{qp,qd,pr,du}=certificates[j];
 verifyBank(u,M,pr,qp);
 for(const [W,y] of du)if(!M.some(m=>W.join()===u.filter(x=>has(m,u,x)).join())||!y)throw Error("not an actual witness");
 for(const x of u)if(du.reduce((s,[W,y])=>s+(W.includes(x)?y:0),0)>qd)throw Error("dual overload");
 if(sum(pr)*den!==qp*num||sum(du)*den!==qd*num)throw Error("fractional value");
}
for(let d=1;d<=6;d++){
 const w=banks[d];verifyBank(U,B.flat(),w,d);
 if(sum(w)!==[0,19,38,57,75,94,112][d])throw Error("repeat count");
}
for(let d of [2,3]){
 verifyBank(H[0],A[0].map(z=>z[1]),solo756[d],d);
 if(sum(solo756[d])!==15*d)throw Error("one hull repeat count");
}
const dual=certificates[2].du;
for(const b of [[2,540],[540,776],[2,722,776],[510,722],[510,572,776],[180,572],[722,726],
 [164,180,726],[2,14,164],[14,216],[164,216,572,756]])
 if(!dual.some(([q,w])=>q.join()===b.join()&&w>0))throw Error("missing tight row");
if(dual.reduce((s,[w,q])=>s+(w.includes(756)?q:0),0)>=6)throw Error("final strict dual load");
```
