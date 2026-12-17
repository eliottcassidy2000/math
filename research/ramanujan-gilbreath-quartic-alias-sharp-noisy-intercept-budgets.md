# Noisy quartic alias certification: 24 fixed reads versus 17 adaptive for one lie

In the quartic modular model of the [eight-intercept certificate](https://github.com/eliottcassidy2000/math/commit/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e), decide whether a marking is legal by querying distinct intercept phases. Up to t binary answers may be false, and up to s answers visibly erased. The task is to decide legality, not to recover the marking or the first stopping checkpoint.

Put d=2t+s+1. For d≤15 the sharp budgets are
```
fixed:    8d
adaptive: 8(t+1)+t+s.
```
There are exactly binom(15,d)^8 optimum fixed banks of phases. If d>15, not even an adaptive strategy can decide with certainty from 2145 distinct phases. The phase restriction matters: repeating the same residue class as if it were a new independent physical query is not allowed.

## Witness groups and fixed reads

There are eight disjoint groups of fifteen phases. An owner conflict is rejected exactly by the queries of its own group, and every phase of that group also rejects the corresponding opposite request. Every illegal marking contains an owner conflict or an opposite request; every legal marking returns YES on every phase. These facts about the marked syndrome, not just the clean budget, are what transfer.

Against one minimal owner conflict and one legal marking, a fixed bank has to contain at least d queries from its group: otherwise an adversary can erase up to s of the differing coordinates and divide the remaining at most 2t into changes on the two transcripts. Groups are disjoint, proving the lower bound. Conversely any d queries per group give distance at least d between the all-YES true word and every illegal true word. Report legal iff at most t of the unerased reports are NO. At optimum no query can be spent outside the eight groups; hence the bank count.

## Adaptive reads and the worst-case transcript

Process the groups in order. In each use distinct phases until t+1 YES reports have arrived; reject immediately on the (t+1)-st NO report overall. If the process reaches the end, accept. Exhaustion cannot occur before a decision: within a group at most t YES, t NO and s erasures can occur without acceptance of that group or rejection, and d phases are available. A legal marking cannot cause rejection, and an illegal marking has at least one entire group whose truthful responses are NO, so cannot be accepted. There are at most 8(t+1) YES reports, and up to t NO and s erasures on an accepting path; a rejecting path trades away at least one of the possible YES reports for its final NO.

For the lower bound, follow any deterministic strategy on the clean all-YES path. On that path it must query at least t+1 phases from every group, or an owner-conflict marking in the missed group could simulate the transcript with t lies. Take the group last to reach that threshold, and keep the clean prefix up to just before the threshold-reaching query. By then at least 8(t+1)−1 reads have occurred. In the last group, give s erasures and t NO reports before any further YES; elsewhere keep saying YES. Until this is done and an additional YES arrives in the last group, both hypotheses fit: the legal marking assigns its lies to the NO reports, and the chosen owner conflict assigns its lies to the t earlier YES reports in its own group. Thus no strategy can finish sooner than 8(t+1)+t+s worst-case. When d>15, instead preassign a common answer at every phase for those two hypotheses, splitting their differing groups into at most s erasures and at most t lies for each hypothesis. This common transcript defeats any adaptive query order as well.

## Replay

The following first rechecks the actual phase partition using the clean certificate's code, then tests the adaptive decoder on the legal string, all minimal owner outcomes, all paired opposite outcomes and an outcome with all groups negative. It exhausts all positions of a single lie and erasure in these checks. The four worst-case totals are 8,17,9,18 for (t,s)=(0,0),(1,0),(0,1),(1,1).
```js
const replay=(()=>{

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");
const masks=[];
for(let b=0;b<2145;b++){
 const L=shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]);
 const ok=f=>L.some(m=>(m&f)===f);
 if(!legal.every(ok))throw Error("legal marking");
 const h=tests.reduce((x,f,i)=>ok(f)?x:x|1<<i,0), owners=h&255;
 if(owners&&(owners&(owners-1)))throw Error("two simultaneous owner conflicts");
 if(owners&& h!==(owners|1<<(8+((31-Math.clz32(owners))%4))))throw Error("paired conflict");
 masks.push(h);
}
const B=[86,88,92,94,146,148,152,154];
if(B.reduce((m,b)=>m|masks[b],0)!==4095||
 D.map((_,i)=>masks.filter(m=>m>>i&1).length).join()!=="15,15,15,15,15,15,15,15")
 throw Error("certificate");

function certify(truth,e,s,bad,missing){
 let q=0,no=0;
 for(let i=0;i<8;i++){
  for(let k=0,yes=0;yes<=e;k++){
   if(k>=15)throw Error("no distinct witness phase");
   const present=q!==missing;
   let ans=!((truth>>i)&1);if(q++===bad)ans=!ans;
   if(present){if(ans)yes++;else if(++no>e)return [false,q];}
  }
 }
 return [true,q];
}
const results=[];
for(const [e,s] of [[0,0],[1,0],[0,1],[1,1]]){
 const cap=8*(e+1)+e+s;
 let high=0;
 for(const truth of [0,...Array.from({length:8},(_,i)=>1<<i),17,34,68,136,255])
 for(let bad=-1;bad<(e?cap:0);bad++)for(let lost=-1;lost<(s?cap:0);lost++){
  const [out,q]=certify(truth,e,s,bad,lost);if(out!==(truth===0)||q>cap)throw Error("decoding");
  high=Math.max(q,high);
 }
 results.push([e,s,high]);
}
return results;
})();
console.log(replay);
```

The [M3c cyclic read atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/69ac64a05b82b5932fdc7b6708a29b018143c3fc) uses adaptive questions to recover a location. Here the query family has private witness groups and the target is just a decision; no location is recovered. The [quartic checkpoint waiting-time census](https://github.com/eliottcassidy2000/math/commit/452fb5d48fcaed01bce634019652b8c089512b5f) retains the chronology, which these phase tests throw away. Neither read budget asserts that the checkpoints are actual consecutive primes or settles Gilbreath's wall.
