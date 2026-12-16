# Fourteen shift-30 masks: exact randomized rejection budget

Add the [certified fourteen-extra tuple](https://github.com/eliottcassidy2000/math/blob/adb771068a14a828df4c69d10314e6bf6ca83072/research/gilbreath-shift-thirty-held-out-wheel-and-certified-fourteen-extra-tuple.md) to the [thirteen-mask rejection catalogue](https://github.com/eliottcassidy2000/math/blob/0c690af8a3dad975f1d2be52d48c6f78aa6eb433/research/gilbreath-shift-thirty-thirteen-near-miss-rejection-frontier.md). This is a finite catalogue of already found near misses, two of which are recorded probable-prime masks rather than certified full prime lists. A probe asks whether a named interior offset is prime; a hit stops the run. No screen here guarantees a hit for a new candidate.

| Objective | Exact cost |
|:---|:---|
| Deterministic worst case, perfect reports | 4 |
| Deterministic worst case, one true hit may be hidden | 8 |
| Mean over the uniform catalogue, perfect reports | 29/14 |
| Worst **expected** cost over individual masks, randomized order, perfect reports | 6951/2896 ≈ 2.400207 |

The first and third optima are both attained by the order (184,288,648,634); the eight-offset robust bank (64,190,40,288,28,498,184,180) hits each mask at least twice. The new certified row escapes the old thirteen-row four-probe order (184,180,40,64). It also changes the robust optimum from seven to eight.

For the randomized result, the adversary picks one mask **before** seeing our random choices. The certificate mixes 13 orders with integer probabilities divided by 26,064. This equalizes the expected cost of all 14 masks at 62,559/26,064. For a matching lower bound, assign the adversary the normalized row weights in the code. Exact integer DP over remaining rows shows that the minimum weighted total latency of **any** order is 62,559. To see why an order suffices, before the first hit the only answer is “miss,” so any adaptive strategy with its coins fixed follows one preordained all-miss path. Drawing a random order gives the same possible distributions of stopping times.

The dual DP adds the weight of each still unresolved row for every probe and moves to the rows where that probe misses. Useless offsets never improve latency or become useful after the unresolved set shrinks. The robust search is different: preserve an offset twice only if there are genuinely two different offsets giving that coverage mask, and select enough offsets to hit each mask twice.

The archive's [different cap-29 minimax and min-sum wheels](https://github.com/eliottcassidy2000/abstract-structures/blob/96f5d33672a3f272e0867521b532e6ef6dba5f43/abstract-concepts/gilbreath-shift-thirty-common-near-miss-minimax-wheel.md) use the same marked lists for a different task: choosing one progression rather than ordering the primality tests once a candidate exists.

## Replay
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
const K=[28,108,156,168,210,214,234,478,486,498,556,634,640,660];
const A=I.map((o,i)=>[o,M[i]|(H.includes(o)?1<<11:0)|(J.includes(o)?1<<12:0)|(K.includes(o)?1<<13:0)]).filter(x=>x[1]),F=16383;
const bit=x=>x?1+bit(x&(x-1)):0;
const hist=new Map(),memo=new Map();
function cost(U,h){if(!U)return [0,0,1,[]];if(!h)return [Infinity,Infinity,0,[]];
 const k=16384*h+U;if(memo.has(k))return memo.get(k);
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
 const by=Array.from({length:14},(_,i)=>C.filter(([,m])=>m>>i&1));
 function dfs(s,t,d,W){if(t===F)return W;if(!d)return null;let high=0;for(const [o,m]of C)if(!W.includes(o))high=Math.max(high,bit(m&~t));
 if(bit(F^s)+bit(F^t)>d*high)return null;
 let V;for(let i=0;i<14;i++)if(!(t>>i&1)){const a=by[i].filter(([o])=>!W.includes(o));if(!V||a.length<V.length)V=a;}
 for(const [o,m]of V){const r=dfs(s|m,t|(s&m),d-1,W.concat(o));if(r)return r;}return null;
 }
 for(let d=5;d<12;d++){const w=dfs(0,0,d,[]);if(w)return [d,w];}
}

const check={three:shortSets(), best4:cost(F,4),unbounded:cost(F,14),robust:double()};
if(check.three.length||check.best4[0]!==29||check.unbounded[0]!==29||check.robust[0]!==8)throw Error(JSON.stringify(check));

const dual=[1260,450,1098,2088,1836,1386,1071,918,738,2241,2016,3942,2466,4554];
const mix=[[1088,[340,648,634,120]],[660,[40,190,498,324,28]],[2757,[498,600,648,324]],[2926,[324,648,634,336]],[4383,[184,640,564,648]],[78,[288,648,634,184]],[1902,[544,648,28,184]],[4062,[648,288,634,184]],[3417,[498,190,40,324,28]],[2757,[40,190,640,184,30]],[894,[184,544,648,28]],[204,[378,288,648,28,30]],[936,[184,544,28,648]]];
const wt=new Int32Array(1<<14),dp=new Int32Array(1<<14);
for(let U=1;U<=F;U++){
 const l=U&-U;wt[U]=wt[U^l]+dual[31-Math.clz32(l)];
 let b=1e9;
 for(const [,m]of A){const V=U&~m;if(V!==U)b=Math.min(b,dp[V]);}
 dp[U]=wt[U]+b;
}
function prices(seq){return Array.from({length:14},(_,i)=>{let j=seq.findIndex(o=>(A.find(a=>a[0]===o)?.[1]??0)>>i&1);if(j<0)throw Error("not a cover");return j+1;});}
const top=Array(14).fill(0);
for(const [w,seq]of mix)prices(seq).forEach((x,i)=>top[i]+=w*x);
if(dp[F]!==62559||wt[F]!==26064||mix.reduce((s,[w])=>s+w,0)!==26064||Math.max(...top)!==62559)throw Error("minimax replay");
console.log({top,deterministic:prices([184,288,648,634]),randomized:62559/26064});

}
analyze();
```
