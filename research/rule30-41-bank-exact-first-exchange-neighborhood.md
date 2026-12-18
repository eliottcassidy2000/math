# The 41-read Rule 30 bank has exactly 65 first exchange neighbors

The [41-read pivot bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) has exactly **65** valid one-for-one replacements by a previously unused half-period class. All are at its last two positions: seven replace the penultimate read and 58 replace the final read. At the following move no two-to-one shortening is possible from any of these 65 banks. Thus a search maintaining correction at every step needs more than one neutral exchange before a two-to-one shortening, for this starting bank.

The first result is exact because removing one position can create a violation only from an old distance-three pair that differs at that position. Each replacement is tested against all such pairs. For the second result, enumerate old distance-three and distance-four pairs, modulo simultaneous antipodal shift: there are 218 and 812 respectively. An old pair at distance at least five cannot become newly tight at distance three after one exchange, which changes distance by at most one. This gives the exact new tight set for every first neighbor. The second move tests all 820 possible deletion pairs in each neighbor, then intersects the half-period masks for all newly tight pairs that lose one separating coordinate. Any newly tight pair losing two separators rules out the deletion outright.

Of 53,300 second deletions, 25,586 pass that latter test. Their tight masks leave only two candidate paths, and they lead to the **same** 40-read bank: keep the first 39 original offsets and add 52,077. It fails: phases 17,797 and 83,334 have distance two there (their separation is 65,537, not just the trivial antipodal partner). The 40-offset candidate was independently checked over every pair within distance two, yielding four bad pairs up to simultaneous antipodal shift. Restoring a just-deleted column instead of using an unused class cannot help: that would be a simple puncture of a first neighbor, covered by the original bank's [no two-to-one exchange](https://github.com/eliottcassidy2000/math/blob/bb529a6b24df7627c56edf9b23087203068fd1c7/research/rule30-41-bank-no-two-to-one-exchange.md) together with its no-puncture check.

## Replay for the exact exchange counts

Five chunks generate all old pairs of distance at most four. Only the first matching chunk counts a pair, and simultaneous antipodes are removed by keeping the representative whose smaller phase is smaller. Test masks are bitsets over the 65,536 offset classes.

```js
const r=(()=>{
const reads=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const L=1<<17,H=L/2, W=new Uint8Array(L), cap=(1n<<42n)-1n;
let x=1n;for(let i=0;i<L;i++){W[i]=Number((x>>41n)&1n);x=(x^((x<<1n)|(x<<2n)))&cap;}
const A=new Uint32Array(L),B=new Uint32Array(L);
for(let j=0;j<41;j++){const T=j<32?A:B;for(let i=0;i<L;i++)if(W[(i+reads[j])&(L-1)])T[i]|=1<<(j%32);}
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const crit=[];
for(let c=0;c<5;c++){
 const l=(41*c/5)|0,r=(41*(c+1)/5)|0, head=new Int32Array(1<<(r-l)),next=new Int32Array(L);head.fill(-1);
 for(let i=0;i<L;i++){
  let key=0;for(let j=l;j<r;j++)key=2*key+((j<32?A[i]:B[i])>>>(j%32)&1);
  for(let k=head[key];k>=0;k=next[k]){
   const a=(A[i]^A[k])>>>0,b=(B[i]^B[k])>>>0;
   const D=pop(a)+pop(b);if(D<3||D>4)continue;
   let old=false;
   for(let f=0;f<c;f++){const lo=(41*f/5)|0,hi=(41*(f+1)/5)|0;let nz=false;for(let j=lo;j<hi;j++)if(((j<32?a:b)>>>(j%32)&1)){nz=true;break}if(!nz){old=true;break}}
   if(!old && Math.min(i,k)<Math.min(i^H,k^H))crit.push([i,k,a,b,D]);
  }
  next[i]=head[key];head[key]=i;
 }
}

const allMasks=crit.map(([a,b])=>{let z=new Uint32Array(H/32);for(let t=0;t<H;t++)if(W[(a+t)&(L-1)]^W[(b+t)&(L-1)])z[t>>>5]|=1<<(t&31);return z});
const neighbors=[];const oldClasses=new Set(reads.map(v=>v%H));
for(let j=0;j<41;j++){
 const req=[];for(let i=0;i<crit.length;i++){const [a0,b0,a,b,d]=crit[i];if(d===3&&(((j<32?a:b)>>>(j%32))&1))req.push(allMasks[i]);}
 outer:for(let t=0;t<H;t++){if(oldClasses.has(t))continue;for(const mask of req)if(!((mask[t>>>5]>>>(t&31))&1))continue outer;neighbors.push([j,t]);}
}
let decoded=[];const hist={};let total=0, surviving=0;
for(const [j,t] of neighbors){
 const e=new Uint32Array(H/32);e.fill(0xffffffff);for(let i=0;i<41;i++){let v=i===j?t:reads[i]%H;e[v>>>5]&=~(1<<(v&31))}
 const tight=[];
 for(let u=0;u<crit.length;u++){let [i,k,a,b,d]=crit[u],v=(allMasks[u][t>>>5]>>>(t&31))&1,old=((j<32?a:b)>>>(j%32))&1;
  if(d-old+v!==3)continue;
  if(v!==old){if(j<32)a=(a^(1<<j))>>>0;else b=(b^(1<<(j-32)))>>>0;}
  tight.push([u,a,b]);
 }
 hist[tight.length]=(hist[tight.length]??0)+1;
 for(let j0=0;j0<41;j0++)for(let k0=j0+1;k0<41;k0++){
  total++;const req=[];let bad=false;
  for(let i=0;i<tight.length;i++){const [u,a,b]=tight[i],s=(((j0<32?a:b)>>>(j0%32))&1)+(((k0<32?a:b)>>>(k0%32))&1);if(s===2){bad=true;break}if(s===1)req.push(allMasks[u]);}
  if(bad)continue;surviving++;
  for(let w=0;w<e.length;w++){
    let m=e[w];for(let u=0;m&&u<req.length;u++)m&=req[u][w];
    while(m){let b=31-Math.clz32(m&-m);decoded.push([j,t,j0,k0,w*32+b]);m=(m&(m-1))|0;}
  }
 }
}
return {neighbors:neighbors.length,distance3:crit.filter(x=>x[4]===3).length,distance4:crit.filter(x=>x[4]===4).length,hist,total,surviving,decoded};})();
if(r.neighbors!==65||r.distance3!==218||r.distance4!==812||
   r.total!==53300||r.surviving!==25586||
   JSON.stringify(r.decoded)!=="[[40,22027,39,40,52077],[40,52077,39,40,22027]]")throw Error("unexpected census");
const w=new Uint8Array(1<<17), cap=(1n<<42n)-1n;let x=1n;
for(let t=0;t<w.length;t++){w[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&cap;}
const bad=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,52077];
if(bad.filter(o=>w[(17797+o)&(w.length-1)]!==w[(83334+o)&(w.length-1)]).length!==2)throw Error("counterpair");
```

This is an exact obstruction for a path of valid fixed banks. It does not rule out direct three-to-two changes without a valid intermediate bank, longer paths, or a completely different 40-read construction.
