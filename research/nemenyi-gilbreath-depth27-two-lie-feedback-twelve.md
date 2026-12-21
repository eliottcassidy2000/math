# Twelve adaptive reports correct two lies on both actual depth-27 fibres

The [fixed-linear lower bound](https://github.com/eliottcassidy2000/math/blob/d5a4856f3ee58cfdea2672b0b110d8f7ab9b9a1f/research/littlewood-gilbreath-depth27-mixed-fault-and-two-lie-banks.md) is 13 reports for each five-bit prime fibre at depth 27. The adaptive optimum is **12**. On the seven-cell raw-shore lane, the policy uses only depths 27 through 29; on the twelve-cell chord lane, depths 27 and 28 suffice. These stopping depths are minimal for their respective whole menus, since the complete menu ending one row sooner has distance only three and cannot correct two lies, even adaptively.

The [actual witnesses and affine parity menus](https://github.com/eliottcassidy2000/math/blob/10edcf867b088f2ff56e52f3e718b6ddc7a33af7/research/littlewood-gilbreath-depth27-chord-realization-nine-read-repair.md) supply all 32 states in each lane. Subtract the known affine offset. The first five phase masks are 1,2,4,8,16; the mask recurrence D^5=1+E+E^4+E^5 gives 19,21,25, and the period is eight since D^8=(D^3)(D^5)=0 on phase differences. Every higher report is the adjacent XOR of the preceding row, by the parity law for absolute differences. The algorithm retains the coordinates of the reports, not only their forms, so equal forms at distinct physical cells are available separately. No physical report is reread.

## Decision tree and its certificate

A node keeps three disjoint candidate sets Z,O,T having exactly zero, one and two mismatches with the *actual queried transcript*. For an answer whose matching candidate set is M, the new sets are Z∩M, (O∩M)∪(Z−M), (T∩M)∪(O−M). Alongside these sets, keep the available cell mask and the remaining attempt budget k. A node can finish immediately only when at most one state remains. A necessary inequality for any winning continuation is
```
|Z| (1+k+choose(k,2)) + |O| (1+k) + |T| <= 2^k .
```
It holds adaptively: for a fixed hidden state distinct future lie-position sets generate distinct transcripts, differing first at the earliest lie position in their symmetric difference. Thus these prunes are safe. At the root k=11 fails, since 32·67=2144>2048. No restriction to linear queries is needed for that lower bound.

The replay constructs a successful tree at k=12 by testing legal queries and recursively requiring both answers to win. It orders the queries by maximum branch weight; the ordering does not justify any prune. The successful tree is then independently traversed for every state and every zero-, one- or two-lie placement up to the fixed attempt horizon. A depth reached early need not pad physical queries in the policy; the padding argument is only for counting. In both cases the winning policy starts at depth 27 position 0. No integer height reconstruction or leading-wall assertion follows.

```js
function solve(L=7,H=2,q=12){
 const pc=x=>{x>>>=0; x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);x=(x+(x>>>4))&0x0f0f0f0f; return (x*0x01010101)>>>24};
 const phase=[1,2,4,8,16,19,21,25];
 const B=[Array.from({length:L},(_,j)=>phase[j%8])];
 for(let r=0;r<H;r++)B.push(B[r].slice(1).map((v,j)=>v^B[r][j]));
 const Q=B.flatMap((row,r)=>row.map((c,i)=>({r,i,c}))).filter(t=>t.c);
 if(Q.length>30)throw Error('too many');
 const masks=Q.map(t=>Array.from({length:32},(_,a)=>a).reduce((m,a)=>m|((pc(a&t.c)&1)<<a),0));
 const memo=new Map(), bin=(t)=>t*(t-1)/2;
 const W=(z,o,t,k)=>pc(z)*(1+k+bin(k))+pc(o)*(1+k)+pc(t);
 const children=(z,o,t,m)=>[[z&~m,(o&~m)|(z&m),(t&~m)|(o&m)],[z&m,(o&m)|(z&~m),(t&m)|(o&~m)]];
 let calls=0;
 function rec(z,o,t,A,k){
  calls++;
  if(pc(z|o|t)<=1)return true;
  if(!k||W(z,o,t,k)>2**k)return false;
  const key=[z,o,t,A,k].join();
  if(memo.has(key))return memo.get(key)>=0;
  let opts=[],seen=new Set();
  for(let i=0;i<Q.length;i++)if(A>>i&1){
   const m=masks[i];if(seen.has(m))continue;seen.add(m);
   const C=children(z,o,t,m), w=C.map(v=>W(...v,k-1)), max=Math.max(...w);
   if(max<=2**(k-1))opts.push({C,i,max,w});
  }
  opts.sort((a,b)=>a.max-b.max||a.i-b.i);
  for(const o of opts){
   const A1=A^(1<<o.i), [i,j]=o.w[0]>=o.w[1]?[0,1]:[1,0];
   if(rec(...o.C[i],A1,k-1)&&rec(...o.C[j],A1,k-1)){memo.set(key,o.i);return true;}
  }
  memo.set(key,-1);return false;
 }
 const A=(1<<Q.length)-1, ok=rec(-1,0,0,A,q);
 if(ok)for(let x=0;x<32;x++)for(let a=0;a<=q;a++)for(let b=a+1;b<=q+1;b++){
  let z=-1,o=0,t=0,R=A,k=q;
  while(pc(z|o|t)>1){
   const i=memo.get([z,o,t,R,k].join());
   if(i===undefined||i<0||!(R>>i&1))throw Error('invalid decision');
   const n=q+1-k,bit=(pc(x&Q[i].c)&1)^+(a===n||b===n);
   [z,o,t]=children(z,o,t,masks[i])[bit];R^=1<<i;k--;
  }
  if(((z|o|t)^(1<<x))!==0)throw Error('invalid recovery');
 }
 const fullDistance=Math.min(...Array.from({length:31},(_,i)=>Q.reduce((w,t)=>w+(pc((i+1)&t.c)&1),0)));
 return {ok,fullDistance,calls,states:memo.size,queries:Q.length,first:Q[memo.get([-1,0,0,A,q].join())]};
}
const raw=solve(7,2,12), chord=solve(12,1,12);
if(!raw.ok||!chord.ok||solve(7,1,12).fullDistance!==3||
   solve(12,0,12).fullDistance!==3||solve(7,2,11).ok)throw Error("frontier");
console.log(raw,chord);
```
