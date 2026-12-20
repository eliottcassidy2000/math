# The seven named cuts save two or three attempts on mixed faults

[Gauss's five-attempt wrong-bit strategy](https://github.com/eliottcassidy2000/math/blob/1409a4d7a1c89807ad9ce982a6913493af45d37b/research/gauss-gilbreath-two-million-one-wrong-interval-five-adaptive.md) records the actual bad-cylinder projection on the two-million-gap seed. Use its four main cuts, both alternate middle cuts, and the zero cut: O=0, A=1094424, B=1319933, E=1319934, F=1319935, C=1319943, D=1319945. The query universe here is the distinct intervals between these seven cuts. The ten baseline prime tests stay intact. The goal is to accept the marked true tape and reject every bad row, not to classify all other tapes producing the correct row.

| Wrong bits | Announced erasures | Sharp adaptive budget on these seven cuts | Sharp unrestricted fixed budget from Shannon |
|---:|---:|---:|---:|
| 1 | 1 | 7 | 9 |
| 1 | 2 | 8 | 12 |
| 2 | 0 | 9 | 12 |
| 0 | 3 | 6 | 9 |

The fixed column is [Shannon's exact distinct-interval law](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md). The adaptive upper bounds are valid for actual certification on the recorded prime fixture and need no interval rereads. The lower bounds in that column are for **this query universe only**, not arbitrary other endpoints.

## Exact projected game

The three implicated wheel blocks have 2,4,8 options. Copy the bad triple condition and displacements from the linked Gauss replay, including the displacement vector of F from its bank classification. Distinct bad row options with the same entire bit vector are one hypothesis. Add the true vector, giving 27 classes. A winning policy need only track which classes remain possible with each number of wrong answers used. An announced erasure has a separate counter, and each physical interval can be removed from the mask only once.

The recurrence requires every feasible answer branch to win. To prune a state, compare the true vector against each remaining bad vector on unused coordinates. If that Hamming distance is at most their two remaining lie budgets plus the shared erasures, an adversary can allocate mismatches and erasures so both hypotheses give the same complete future transcript. The same criterion applies if the number of remaining attempts is already below that sum plus one. A query whose true answer is constant among all remaining candidates never helps a guaranteed strategy: its honest-answer branch keeps the same candidates and resources but loses one attempt. The search tests each remaining distinguishing query and all nonempty report branches. Taking the first winning query in each state extracts a no-reread policy.

The earlier [named tetrahedron result](https://github.com/eliottcassidy2000/math/blob/1904d5ada35a0dd7587b1367404c271cb0fa0e12/research/gilbreath-two-million-tetrahedron-adaptive-erasure-gap.md) shows why the spare cuts are not merely bookkeeping. The original six-interval universe cannot handle even one wrong answer plus one erasure, while this seven-cut universe can and gives a better budget than any fixed bank. In particular treating a wrong answer as just an announced erasure would give the wrong table.

```js
const audit = ()=>{
const V={O:[0,0],A:[0,-1],B:[0,-1,-1,-1],E:[0,-1,-1,0],F:[0,-1,0,0],C:[0,0,0,1,1,1,1,1],D:[0,1,1,1,1,0,1,1]},ids={O:0,A:0,B:1,E:1,F:1,C:2,D:2};
const names=Object.keys(V),Q=[];for(let i=0;i<names.length;i++)for(let j=i+1;j<names.length;j++)Q.push(names[i]+names[j]);let R=new Set([0]);
for(let a=0;a<2;a++)for(let b=0;b<4;b++)for(let c=0;c<8;c++)if(a===1||b===1||((b===0||b===2)&&c>=2)){
 let z=0,s=[a,b,c];Q.forEach(([x,y],i)=>{if(V[x][s[ids[x]]]!==V[y][s[ids[y]]])z|=1<<i;});if(!z)throw Error("bad zero");R.add(z);
}
R=[...R];if(R.length>=31)throw Error(R.length);const ALL=(1<<R.length)-1;const U=Q.map((q,i)=>R.reduce((s,x,j)=>s|((x>>i&1)<<j),0));const MAX=(1<<U.length)-1;
const pop=i=>{let c=0;while(i){i&=i-1;c++;}return c;};
function calc(L,E){for(let d=0;d<=9;d++){const seen=new Map();function ok(s,a,b,u,e,t){let r=s|a|b;if(!(r&1)||!(r&~1))return true;if(!t)return false;
 const c=s&1?0:a&1?1:2;for(let v=r&~1;v;v&=v-1){const bit=v&-v,k=31-Math.clz32(bit),c2=s&bit?0:a&bit?1:2, need=2*L-c-c2+e+1;if(t<need||pop(R[k]&u)<need)return false;}
 const key=[s,a,b,u,e,t].join();if(seen.has(key))return seen.get(key);let yes=false;
 for(let v=u;v;v&=v-1){const bit=v&-v,i=31-Math.clz32(bit),m=U[i],w=u^bit;if(!(r&m)||!(r&~m))continue;let good=true;for(const x of [m,ALL^m])if(!ok(s&x,(a&x)|(L?s&(ALL^x):0),(b&x)|(L>=2?a&(ALL^x):0),w,e,t-1)){good=false;break;}if(good&&(!e||ok(s,a,b,w,e-1,t-1))){yes=true;break;}}
 seen.set(key,yes);return yes;}
 if(ok(ALL,0,0,MAX,E,d))return d;
 }return null;}
const a=[];for(const [l,e] of [[1,1],[1,2],[2,0],[0,3]]){const x=[[l,e],calc(l,e)];a.push(x);}return {states:R.length,min:Math.min(...R.slice(1).map(pop)),a};
};
const result=audit();
if(JSON.stringify(result)!=='{"states":27,"min":6,"a":[[[1,1],7],[[1,2],8],[[2,0],9],[[0,3],6]]}')throw Error(JSON.stringify(result));
```

Archive draws: [ternary tetrahedral contact codes](https://github.com/eliottcassidy2000/math/commit/bb56359432830bcdbcceafe4e48b541055e4aaa1) use physical edges as the query names, [quartic cycle marks](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde) separate switching invariance from what an individual comparison sees, and [three-way mixed receipts](https://github.com/eliottcassidy2000/math/blob/685248912ff172413bf5e33a3846e51b36e5fa8b/05-knowledge/results/three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md) motivate retaining both competing budgets on the very same witness. This is a finite row-161 certificate, not an infinite statement.
