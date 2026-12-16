# A single added gap jumps from 30 to 78, 150 and 750 as the wheel grows

The [single-letter correction on the 5·7·11 wheel](https://github.com/eliottcassidy2000/math/blob/5bd9917174365a8d6f59271a67b275dd078c985a/research/littlewood-gilbreath-wheel-single-added-gap-30-not-24.md) is very sensitive to the choice of wheel. Retain the two gaps 6 and 12 and allow exactly one extra positive even gap. Require a preceding 4, then a marked first 6, and an infinite legal continuation. The sharp minimum extra gap is:

| Wheel primes beyond 2 and 3 | Minimum extra gap | Marked viable normalized phases |
|---|---:|---:|
| 5,7 | 18 | 12 |
| 5,7,11 | 30 | 93 |
| 5,7,11,13 | 78 | 802 |
| 5,7,11,13,17 | 150 | 10,646 |
| 5,7,11,13,17,19 | 750 | 136,169 |

These are finite wheel thresholds, not bounds on the occurrence of prime gaps and not small-wall reset statements. In particular the result does not contradict the smaller ceilings when several new gap sizes are allowed.

## Why a cut test is not enough

A lone new gap not divisible by 3 can occur at most once, because the two nonzero residues mod 3 and its fixed signed increment do not permit a second use. The base alphabet already has a periodic obstruction modulo 5·7. It suffices to scan added gaps 6a. Divide residues by 6 modulo the wheel product M (excluding 2 and 3). On surviving residues the arcs are +1,+2,+a. To decide whether there is an infinite path from a mark, delete sinks repeatedly, maintaining the live outdegree of predecessors. Every infinite path avoids deleted nodes; conversely every remaining node has a remaining successor, giving an infinite path and an eventual cycle. The initial 4 costs one predecessor check at normalized distance 4/6 mod M; the first 6 asks that the +1 successor remains.

On the 5·7·11·13 wheel, normalized gaps a=7 (raw 42) and a=10 (raw 60) have **an edge crossing every straight cut** in the infinite periodic residue line. Nevertheless the entire quotient graph is peeled away. Thus local cut coverage does not certify that the successive crossings belong to the same path.

The three new viable wheels have simple deterministic certificates: from start x=M−2 take the marked +1, then always choose the smallest retained successor step. For 13 and 17 the resulting one-turn cycles are 972 and 9,799 gaps respectively, with one transient marked step. For 19 the one-turn cycle has 35,618 gaps after 140 steps. These lengths are witness lengths, not minima.

## Exact replay
```js
const check=(P,F)=>{
const M=P.reduce((a,b)=>a*b,1), ok=new Uint8Array(M);ok.fill(1);
for(const p of P)for(let x=0;x<M;x+=p)ok[x]=0;
let inv=1;while((6*inv)%M!==1)inv++;const shift=4*inv%M;
const ans=[];
for(let a=3;a<=F;a++){
 const S=[1,2,a],deg=new Uint8Array(M),Q=new Int32Array(M);let n=0,i=0;
 for(let x=0;x<M;x++)if(ok[x]){for(const s of S)deg[x]+=ok[(x+s)%M];if(!deg[x])Q[n++]=x;}
 while(i<n){const x=Q[i++];for(const s of S){const y=(x+M-s)%M;if(ok[y]&&--deg[y]===0)Q[n++]=y;}}
 let viable=0, marked=0, phase=-1, cut=-1;
 for(let x=0;x<M;x++)if(deg[x]){viable++;if(ok[(x+M-shift)%M]&&deg[(x+1)%M]){marked++;phase=x;}}
 if(!viable&&M<100000){outer:for(let x=0;x<M;x++){for(const s of S)for(let d=0;d<s;d++)if(ok[(x+M-d)%M]&&ok[(x+s-d)%M])continue outer;cut=x;break;}}
 ans.push([a,viable,marked,phase,cut]);if(marked)break;
}
return {M,P,ans};
};
const witness=(P,a,start)=>{
 const M=P.reduce((a,b)=>a*b,1),ok=new Uint8Array(M).fill(1),deg=new Uint8Array(M),Q=new Int32Array(M);for(const p of P)for(let x=0;x<M;x+=p)ok[x]=0;
 const S=[1,2,a];let n=0,i=0;for(let x=0;x<M;x++)if(ok[x]){for(const s of S)deg[x]+=ok[(x+s)%M];if(!deg[x])Q[n++]=x;}
 while(i<n){const x=Q[i++];for(const s of S){const y=(x+M-s)%M;if(ok[y]&&--deg[y]===0)Q[n++]=y;}}
 const seen=new Int32Array(M).fill(-1),walk=[1];let x=(start+1)%M;while(seen[x]<0){seen[x]=walk.length;const s=S.find(s=>deg[(x+s)%M]);if(s===undefined)throw Error(x);x=(x+s)%M;walk.push(s);}
 const k=seen[x], period=walk.slice(k);return {start,k,len:period.length,turns:period.reduce((x,y)=>x+y,0)/M};
};
for(const [P,k,n] of [
  [[5,7],3,12], [[5,7,11],5,93], [[5,7,11,13],13,802],
  [[5,7,11,13,17],25,10646], [[5,7,11,13,17,19],125,136169]
]){
  const R=check(P,k), end=R.ans.at(-1);
  if(end[0]!==k || end[2]!==n || R.ans.slice(0,-1).some(x=>x[1]))throw Error(P);
  if(P.at(-1)===13 && R.ans.filter(x=>x[0]===7||x[0]===10).some(x=>x[4]!==-1))
     throw Error("missed a global cut");
}
for(const [P,k,t,len] of [
 [[5,7,11,13],13,1,972],
 [[5,7,11,13,17],25,1,9799],
 [[5,7,11,13,17,19],125,140,35618]
]){
 const M=P.reduce((a,b)=>a*b,1), w=witness(P,k,M-2);
 if(w.k!==t||w.len!==len||w.turns!==1)throw Error(JSON.stringify(w));
}
```
