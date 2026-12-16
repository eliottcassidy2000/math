# Adding the second large-start near miss breaks both three-probe menus

Extend the [twelve-row early rejection catalogue](https://github.com/eliottcassidy2000/math/blob/9e3cf9777651547418279ddbb135ae3fda03d115/research/gilbreath-shift-thirty-three-probe-near-miss-rejection.md) by adding the second large-start row 142527596641716489567115963 from the [completed four-wheel scans](https://github.com/eliottcassidy2000/math/blob/f4d8313f7d79e43e42b911e01c56396b4ad1dbf2/research/gilbreath-shift-thirty-four-completed-screen-union-and-near-miss-certificates.md). The new recorded extra-prime mask is {16,40,84,120,150,280,288,304,336,466,544,564,600}. Neither of the old three-probe menus intersects it.

For these **thirteen recorded masks**, exactly **four** probes are needed for perfect reports, and **seven** if one true hit can disappear. One ordered optimal four-probe menu is (184,180,40,64), stopping 6,4,2,1 rows on the successive tests. The exact uniform-catalogue mean is **24/13** even if the worst-case budget is unrestricted; fifty orders attain the mean. A robust bank is {40,64,180,184,364,544,570}. As before, only the first eleven masks are complete certified prime lists. The large-start masks use all recorded probable primes, with at least one certified extra per row in the linked Lucas note. This is a finite retrospective screen, not a guarantee on new candidates.

For the mean calculation, branch only through misses, since the first confirmed extra prime rejects a candidate. At unresolved row set U, a fresh useful probe o costs |U| total units aggregated over the rows and leaves U minus its hit mask; no previously used offset is useful on U. The recurrence minimizes over all such probes. Any useful probe removes at least one row, so a 13-step horizon removes no candidate policy. For robustness each row needs two distinct retained hits, and duplicate offset masks are retained up to multiplicity two. The lower-bound replay does not use submask dominance.

```js
function analyze(){

const starts=[476684419,2076675049,12358070173,13768675369,34457342473,36045725983,
 80826121279,136206964909,152444302333,237069151873,282895404079]
const E=[0,60,124,198,274,334,430,490,550,610,670]
const H=[64,190,322,382,472,484,570,588,624,648]
const P=[],f=new Uint8Array(532000)
for(let p=2;p<f.length;p++)if(!f[p]){P.push(p);for(let j=p*p;j<f.length;j+=p)f[j]=1}
function ip(n){for(const p of P){if(p*p>n)return true;if(n%p===0)return false}throw Error("bound")}
const I=Array.from({length:334},(_,i)=>2*(i+1)).filter(i=>!E.includes(i))
const M=I.map(o=>starts.reduce((m,s,i)=>m|(+ip(s+o)<<i),0))

const J=[16,40,84,120,150,280,288,304,336,466,544,564,600];
const A=I.map((o,i)=>[o,M[i]|(H.includes(o)?1<<11:0)|(J.includes(o)?1<<12:0)]).filter(x=>x[1]),F=8191;
const bit=x=>x?1+bit(x&(x-1)):0;
const hist=new Map(),memo=new Map();
function cost(U,h){if(!U)return [0,0,1,[]];if(!h)return [Infinity,Infinity,0,[]];
 const k=8192*h+U;if(memo.has(k))return memo.get(k);
 let R=[Infinity,Infinity,0,[]],P=bit(U);
 for(const [o,m]of A){const V=U&~m;if(V===U)continue;const [b,d,n,w]=cost(V,h-1);
   if(P+b<R[0])R=[P+b,1+d,n,[o,...w]];else if(P+b===R[0]&&Number.isFinite(b))R[2]+=n;
 }
 memo.set(k,R);return R;
}
function shortSets(){let AA=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)if((A[i][1]|A[j][1]|A[k][1])===F)AA.push([A[i][0],A[j][0],A[k][0]]);return AA;}
function double(){
 const t=2,B=[];for(const [o,m]of A)if(B.filter(x=>x[1]===m).length<t)B.push([o,m]);
 const C=B;
 const by=Array.from({length:13},(_,i)=>C.filter(([,m])=>m>>i&1));
 function dfs(s,t,d,W){if(t===F)return W;if(!d)return null;let high=0;for(const [o,m]of C)if(!W.includes(o))high=Math.max(high,bit(m&~t));
 if(bit(F^s)+bit(F^t)>d*high)return null;
 let V;for(let i=0;i<13;i++)if(!(t>>i&1)){const a=by[i].filter(([o])=>!W.includes(o));if(!V||a.length<V.length)V=a;}
 for(const [o,m]of V){const r=dfs(s|m,t|(s&m),d-1,W.concat(o));if(r)return r;}return null;
 }
 for(let d=5;d<12;d++){const w=dfs(0,0,d,[]);if(w)return [d,w];}
}
return {three:shortSets(),depth:Array.from({length:5},(_,i)=>[i+2,cost(F,i+2)]),robust:double(), unbounded:cost(F,13)};

}
const r=analyze();
if(r.three.length||r.depth[2][1][0]!==24||r.unbounded[0]!==24||
   r.unbounded[2]!==50||r.robust[0]!==7)throw Error(JSON.stringify(r));
```

Archive interfaces: the [unextended catalogue](https://github.com/eliottcassidy2000/math/blob/9e3cf9777651547418279ddbb135ae3fda03d115/research/gilbreath-shift-thirty-three-probe-near-miss-rejection.md), [different min-sum and minimax targeted wheels](https://github.com/eliottcassidy2000/abstract-structures/blob/96f5d33672a3f272e0867521b532e6ef6dba5f43/abstract-concepts/gilbreath-shift-thirty-common-near-miss-minimax-wheel.md), and [named threshold twin covers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/locked-components-and-matchable-buffers.md) distinguish a fixed menu, its ordering, and the addresses at which it certifies a reject.
