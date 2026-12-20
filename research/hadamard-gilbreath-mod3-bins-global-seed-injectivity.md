# Mod 3 and two-value bins make the whole row-110 parity map injective

[Cauchy's two-track inverse](https://github.com/eliottcassidy2000/math/blob/d63ee74394b3671c918dab32bb6ab06d6491f965/research/cauchy-gilbreath-row110-recover-raw-parity-two-track-mod3.md) finds only one preimage of the actual row-110 parity word. For the same positive bins {1,2}, {3,4}, … on the prefix of 262,144 prime half-gaps, the map is actually **one-to-one on every mod-3-compatible completion**, not just over the true output. This does not supply that output.

Let a bin with lower member 1 mod 3 be called a switch. After the anchor 3, a permitted position has residue 1 or 2. At a switch exactly one candidate half-gap is legal, and the outgoing residue is the opposite of the incoming residue. Comparing two tapes, their flip bit at this gap is 1 iff their incoming residues differ, and that difference indicator survives the switch. Two adjacent switch bins therefore force the two corresponding flip bits to be equal, without knowing either starting residue.

If two tapes have the same row-110 parity, their raw parity difference is 128-periodic (apply the remaining 18 binary differences). Each bin contains one even and one odd member, so its parity difference equals its flip bit. Put an equality edge on the cycle of 128 phase positions whenever a consecutive switch pair witnesses it. In the actual bin list, **127 distinct cycle edges already occur within the first 3,191 bins**: the only missing edge is 116→117. The cycle minus one edge is connected, so every flip bit is equal. A constant-zero flip is the original tape; a constant-one flip is impossible already at gap index 8 (zero based), starting both tapes at 3. The replay propagates only the two possible residue pairs for this last test. Thus even hypothetical nonprime completions have distinct seed words. The same proof works for any positive depth at most 128 if the entire output parity row is supplied and the prefix contains these witnesses.

## Sharp information count, not a supply of the seed

Starting at 3 and using the supplied bins, the total number C of possible mod-3 paths is strictly between 2^104782 and 2^104783. The injectivity theorem says there are exactly C distinct possible row-110 parity words. Any procedure that always identifies the seed from these data and additional yes/no observations therefore needs **at least 104,783 additional bits in the worst case**. This is sharp if observations can be arbitrary binary predicates, by ranking the compatible paths; no claim of a matching physical seed-coordinate bank is made. Sequentially scanning the bins left to right (reading a choice only when both are still legal) uses 118,519 reads on the actual tape and has a worst case of 174,391 on this mod-3 model.

The count is an exact two-state ledger, not a statistical model: on lower-bin residues 0,1,2 the path-count vector (A,B) changes to (A+B,B), (B,A), (A,A+B), respectively. No checkpoint prime, endpoint, or actual individual gap is an observation in the counting model beyond the anchor, the supplied bins and the mod-3 screen. Stronger prime tests or a promise of prime adjacency change the model and are not subject to this bit bound.

```js
function inject(N=262144){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
 for(let m=3;m<S.length&&P.length<N+1;m+=2)if(!S[m]){P.push(m);for(let j=m*m;j<S.length;j+=2*m)S[j]=1;}
 const h=Uint8Array.from({length:N},(_,i)=>{const g=(P[i+1]-P[i])/2;return g-1+(g&1);}),w=Array(128).fill(-1);
 for(let i=1;i<N-1;i++)if(h[i]%3===1&&h[i+1]%3===1&&w[i%128]<0)w[i%128]=i;
 let states=[[0,0]],fail=null;
 for(let i=0;i<N;i++){
 const z=new Map();
 for(const [a,b] of states)for(let k=0;k<2;k++){
  const x=(a+2*(h[i]+k))%3,y=(b+2*(h[i]+1-k))%3;
  if(x&&y)z.set(x+3*y,[x,y]);
 }
 states=[...z.values()];
 if(!states.length){fail=i;break;}
 }
 return {w,missing:w.flatMap((p,i)=>p<0?[i]:[]),latest:Math.max(...w),fail,tested:h.slice(0,Math.max(...w)+2),states};
}
function mod3ledger(N=262144){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
 for(let m=3;m<S.length&&p.length<N+1;m+=2)if(!S[m]){p.push(m);for(let j=m*m;j<S.length;j+=2*m)S[j]=1;}
 const raw=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2),low=raw.map(x=>x-1+(x&1));
 let a=0n,b=0n;for(const h of [low[0],low[0]+1])if(h%3){if((2*h)%3===1)a++;else b++;}
 const hist=[0,0,0],snap=[];
 for(let i=1;i<N;i++){
  const t=low[i]%3;hist[t]++;
  if(t===0){a=a+b;}else if(t===1){[a,b]=[b,a];}else{b=a+b;}
  if(((i+1)&i)===0)snap.push([i+1,(a+b).toString(2).length]);
 }
 const count=a+b,bits=(count-1n).toString(2).length;
 const INF=1000000;
 let c=[0,0,0],w=[0,0,0];
 for(let i=N-1;i>=0;i--){
   const next=[INF,INF,INF],W=[-INF,-INF,-INF];
   for(let s=i===0?0:1;s<=(i===0?0:2);s++){
     const to=[low[i],low[i]+1].map(h=>(s+2*h)%3).filter(v=>v!==0&&c[v]!==INF);
     if(to.length){next[s]=+(to.length>1)+Math.max(...to.map(v=>c[v]));W[s]=+(to.length>1)+Math.min(...to.map(v=>w[v]));}
   }c=next;w=W;
 }
 let s0=0,actual=0;for(let i=0;i<N;i++){
  const options=[low[i],low[i]+1].filter(h=>(s0+2*h)%3!==0);
  actual+=+(options.length===2);s0=(s0+2*raw[i])%3;
 }
 return {N,last:p.at(-1),bits,strict:count===(1n<<BigInt(bits)),head:count.toString(16).slice(0,16),hist,snap,worst:c[0],best:w[0],actual};
}
const x=inject(), w=x.w.map((i,j)=>[i,j]).sort((a,b)=>b[0]-a[0]);
const y=mod3ledger();
if(x.missing.length||w[0][1]!==116||w[1][0]+2!==3191||
   x.fail!==8||y.N!==262144||y.last!==3681151||y.bits!==104783||y.strict||
   y.actual!==118519||y.worst!==174391)throw Error("checkpoint");
```
