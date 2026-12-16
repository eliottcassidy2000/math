# Shift 30: exact rejection budgets for two or three lost hits

Use the [thirteen-row near-miss catalogue](https://github.com/eliottcassidy2000/math/blob/0c690af8a3dad975f1d2be52d48c6f78aa6eb433/research/gilbreath-shift-thirty-thirteen-near-miss-rejection-frontier.md), with one probe per named physical offset. If up to e true hits are lost, every row must be hit at least e+1 times. This also gives the worst-case budget with feedback when there are no false positive reports: on the hypothetical all-miss transcript the read sequence is fixed up to its first positive, and any row with ≤e hits can imitate all misses. The fixed multicover attains the lower bound.

For e=0,1,2,3 the exact budgets are **4,7,10,14**. Two lost hits require ten offsets, for example 648,64,570,40,288,544,180,184,364,378. Three lost hits require fourteen; a witness and exact replay are below. These are over the known catalogue, including the two large-start rows of recorded probable primes. No claim that every listed hit in those rows is individually certified, or that a new start must be caught.

The pruning step is safe for distinct probes: sort by hit-mask size, and discard an offset only if at least k **retained** offsets contain its entire hit mask. If a candidate k-cover uses the discarded offset, any missing row in its mask has fewer than k retained witnesses already selected, so at least one dominator is free. Substituting it does not reduce any row's effective coverage capped at k. Repeat. The exact branch then chooses any deficient row and orders its available probes. Each solution has a first selected member in that order; forbidding all preceding members partitions the search without excluding a solution. Finally the sum of the d largest residual single-probe gains upper-bounds what d additional probes can supply. This is an explicit method of tracking named coverage at every layer, not a universal prime sieve.

```js
const A=[[4,264],[10,322],[12,8],[16,4096],[18,64],[24,512],[28,96],[30,330],[36,544],[40,5153],[52,1024],[54,1024],[58,1408],[64,2178],[70,40],[78,3],[82,66],[84,4096],[88,1088],[94,4],[100,1056],[102,72],[108,512],[112,1],[114,50],[120,5250],[136,512],[138,1164],[144,195],[150,4100],[154,16],[156,256],[162,1025],[168,1],[180,779],[184,1238],[190,2060],[192,1032],[204,564],[208,4],[210,32],[220,7],[226,36],[228,1040],[232,1],[234,512],[238,1026],[246,260],[250,18],[252,130],[256,560],[264,528],[268,96],[276,516],[280,4114],[288,4768],[294,18],[298,24],[304,4129],[312,1153],[316,256],[322,2048],[324,1698],[336,4116],[340,566],[346,20],[352,1],[354,513],[358,16],[360,1],[364,112],[366,20],[372,2],[376,272],[378,1052],[382,2048],[388,561],[390,140],[394,8],[396,256],[400,392],[402,128],[406,48],[408,129],[414,78],[418,73],[420,401],[424,3],[432,64],[442,64],[444,202],[448,768],[456,4],[466,4384],[472,2048],[480,5],[484,2052],[486,32],[498,272],[502,1025],[504,12],[508,1024],[514,659],[516,260],[520,76],[522,11],[528,512],[532,1024],[534,1056],[540,1280],[544,4618],[556,16],[562,1096],[564,4136],[568,14],[570,2308],[576,4],[582,2],[586,784],[588,2048],[592,130],[598,1024],[600,4238],[604,1408],[606,512],[616,4],[618,256],[624,2177],[628,256],[630,512],[634,8],[640,512],[642,66],[646,512],[648,2369],[652,1026],[654,1024],[658,648],[660,4],[666,16]];
const pop=x=>x?1+pop(x&(x-1)):0,notify=()=>{};
const solve=function solve(k){
 // Removing a dominated probe is legitimate only if there are at least k different dominators
 // with no mutual deletion; this filter uses retained witnesses in decreasing size order.
 let B=[];for(let [o,m] of A.slice().sort((a,b)=>pop(b[1])-pop(a[1])))if(B.filter(([,n])=>(m&n)===m).length<k)B.push([o,m]);
 let M=B.map(x=>x[1]), O=B.map(x=>x[0]), by=Array.from({length:13},(_,j)=>M.map((m,i)=>m>>j&1?i:-1).filter(i=>i>=0));
 for(let D=4;D<17;D++){let nodes=0;const used=new Uint8Array(M.length), rem=Array(13).fill(k), route=[];
  function go(d,need){nodes++;if(!need)return route.slice();if(!d)return null;let target=-1,Bk=null,z=0;
   for(let j=0;j<13;j++)if(rem[j]){z|=1<<j;let L=by[j].filter(i=>!used[i]);if(L.length<rem[j])return null;if(!Bk||L.length<Bk.length){Bk=L;target=j;}}
   let hi=Array(d).fill(0);for(let i=0;i<M.length;i++)if(!used[i]){let v=pop(M[i]&z);for(let j=0;j<d;j++)if(v>hi[j]){[v,hi[j]]=[hi[j],v];}}if(need>hi.reduce((s,j)=>s+j,0))return null;
   Bk.sort((a,b)=>pop(M[b]&z)-pop(M[a]&z));const fixed=[];
   for(let i of Bk){used[i]=1;fixed.push(i);route.push(O[i]);let hit=M[i]&z;for(let j=0;j<13;j++)if(hit>>j&1)rem[j]--;let r=go(d-1,need-pop(hit));for(let j=0;j<13;j++)if(hit>>j&1)rem[j]++;route.pop();if(r)return r;}
   for(let i of fixed)used[i]=0;return null;
  }
  let r=go(D,13*k);if(r){notify(JSON.stringify({k,D,r,nodes,stock:B.length}));return {k,D,r,nodes,stock:B.length};}
 }
};
const out=[1,2,3,4].map(solve);
if(out.map(x=>x.D).join()!=="4,7,10,14")throw Error("budget");
for(const {k,r} of out){
 if(new Set(r).size!==r.length)throw Error("reread");
 for(let i=0;i<13;i++)if(r.filter(o=>A.find(x=>x[0]===o)[1]>>i&1).length<k)throw Error("witness");
}
```
