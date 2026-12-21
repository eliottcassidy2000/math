# Direct raw-data certificates for 100 depth-six residual prime panels

This extends the [seven-panel direct verifier](./euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) to the complete set of 100 depth-six residual panels in [Fermat's two-million replay](./fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md). The old cap, parity-set and ladder criteria select the actual panels in the first place. Once the panel indices are named, their answers are certified **without assuming the folded cap or even-lane promise**. This distinction matters: no result about all prime arrays or the leading prime-2 wall follows.

Give the verifier width-four half-gap bands, each half-gap's parity, and a shared bank of **276 indexed mod-3 residues**, including 100 panel starts. Enumerate the tapes staying in the two nonzero prime classes and matching the marks at their given indices. The bank was found by dynamic programming to limit the number of tapes, then adding marks to cut out wrong-apex witnesses, and deleting redundant marks across overlapping panels. Neither the number of marks nor the replay cost is asserted optimal.

The bank leaves **78,760 total compatible tapes** counted separately by panel, at most 3,167 in any one panel. Every panel has a unique height across all its compatible tapes. Ninety-two panels are cold; the eight hot ones are all height 2:

| Starting fold | Last-prime label |
|---:|---:|
| 10 | 227363 |
| 10 | 227377 |
| 10 | 407401 |
| 10 | 435817 |
| 10 | 435859 |
| 30 | 610439 |
| 10 | 790529 |
| 10 | 1053617 |

No exact gap or endpoint span restricts the enumeration. The computed actual apex is used only as the proposed answer being checked against *every* completion. The early cold shortcut is valid because a row entirely in {0,1} stays binary, and the final parity is already fixed by the raw parity tape. A DP count cap is a rejection of the certificate search, never a declaration of success.

## Reproducible replay

```js
const N=2000000,ds=[10,30,60,100,122,150],T=6,B=2*T+2;
const comp=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!comp[i])for(let j=i*i;j<=N;j+=i)comp[j]=1;
const primes=[];for(let p=3;p<=N;p+=2)if(!comp[p])primes.push(p);
const D=new Uint16Array(151),ring=ds.map(()=>new Uint8Array(B)),out=[];
for(let t=1;t<primes.length;t++){
 let x=(primes[t]-primes[t-1])/2;
 for(let j=0;j<=Math.min(t-1,150);j++){let q=D[j];D[j]=x;x=Math.abs(x-q);}
 for(let j=0;j<ds.length;j++){
  let d=ds[j],b=ring[j];b[t%B]=D[d];if(t-B<d)continue;
  let y=Array.from({length:B},(_,i)=>b[(t-B+1+i)%B]), M=Math.max(...y);
  if(M<2||M>3||y.some((x,i)=>!(i%2)&&x>1))continue;
  let z=y.filter((x,i)=>!(i%2)),a=y.filter((x,i)=>i%2).map(x=>(1<<(x%2))|(x%2+2<=M?1<<(x%2+2):0)), cost=a.map(()=>0),ladder=false;
  while(a.length>1){
   let g=z.slice(1);if(g.length>=3&&(g.length%2)&&g.every((x,i)=>x===(1^(i%2))))ladder=true;
   const c=[];for(let i=0;i<g.length;i++){let v=0;for(let x=0;x<=M;x++)for(let y=0;y<=M;y++)if((a[i]>>x&1)&&(a[i+1]>>y&1))v|=1<<Math.abs(Math.abs(x-g[i])-Math.abs(y-g[i]));c.push(v);}
   cost=g.map((x,i)=>Math.min(cost[i],cost[i+1])+x);a=c;z=g.map((x,i)=>x^z[i]);
  }
  if(cost[0]>M-2||ladder||!(a[0]>>(2+z[0])))continue;
  const C=primes.slice(t-B-d,t+1);
  out.push([d,primes[t],C]);
 }
}

const run=(R,marks,limit=8192)=>{
 const b=R.b,C=R.C,N=b.length,dp=Array.from({length:N+1},()=>[0,1,1]),allowed=(r,i)=>r&&(!marks.has(C[i])||r===C[i]%3);
 for(let i=N-1;i>=0;i--)for(let r=1;r<=2;r++){let x=(r+2*b[i])%3,y=(x+1)%3;dp[i][r]=Math.min(limit+1,(allowed(x,i+1)?dp[i+1][x]:0)+(allowed(y,i+1)?dp[i+1][y]:0));}
 const cnt=dp[0][C[0]%3],a=new Uint8Array(N),z=new Uint8Array(N);
 if(cnt>limit)return{cnt,ok:false};
 let bad;function go(i,r){if(i===N){z.set(a);for(let k=N-1;k;k--){let x=0;for(let j=0;j<k;j++)x|=z[j]=Math.abs(z[j]-z[j+1]);if(x<=1&&R.target<=1)return true;}if(z[0]===R.target)return true;bad=Array.from(a);return false;}for(let w=b[i];w<=b[i]+2;w+=2){let s=(r+2*w)%3;if(allowed(s,i+1)&&dp[i+1][s]){a[i]=w;if(!go(i+1,s))return false;}}return true;}
 return {cnt,ok:go(0,C[0]%3),bad};
};
const bank=new Set([1091,8719,8737,8887,59539,59561,59753,59809,59957,117577,117751,117779,151483,151507,151523,151673,152767,152879,152939,152941,185543,185641,185699,201907,202243,202339,202381,227053,227089,227207,227233,227299,235559,236479,236527,236563,236609,236749,236867,236893,236983,237143,273943,273997,294277,294467,294499,294551,294751,343313,343481,360509,360781,360803,360851,360869,360947,360959,361111,391627,391739,407177,407311,407347,407359,435559,435577,435647,435679,435731,435733,435763,435839,463459,463501,472721,472799,473101,473147,473191,473351,581041,581429,581447,582391,609701,609743,609907,609913,609979,609991,610199,618329,618571,618637,618991,625819,625831,625969,626147,636817,636829,637079,637283,637409,637423,659653,659917,703123,703139,703169,703321,703411,703489,703679,718657,718897,790241,790277,790327,790369,834797,834811,834947,834949,835019,835117,835427,835453,956909,956941,957211,957403,957419,957499,957547,1031521,1031923,1032067,1032211,1032259,1053319,1053361,1053497,1053557,1053617,1058257,1058287,1058479,1069921,1077203,1077353,1077733,1077763,1082573,1082999,1083119,1083191,1083211,1149991,1150403,1150423,1150531,1150579,1191199,1191499,1191793,1191809,1192039,1240199,1240523,1240553,1240979,1241039,1241159,1241173,1241249,1241627,1241923,1242089,1242121,1242181,1242193,1242347,1242379,1242419,1242457,1242629,1242757,1261531,1261769,1261801,1261963,1262119,1301393,1301851,1301879,1301941,1301957,1301959,1307347,1309691,1314659,1314673,1314809,1314941,1315177,1315289,1315373,1355693,1375853,1376191,1446091,1446113,1446167,1446187,1446197,1446233,1446427,1446689,1446719,1453939,1453943,1454053,1454209,1454371,1454533,1458319,1458463,1458629,1458631,1458817,1458883,1464241,1464769,1464811,1506877,1572587,1572607,1572629,1572647,1572911,1573021,1573037,1573079,1573081,1573109,1573111,1573153,1573237,1573283,1573339,1633679,1633693,1709963,1709971,1710167,1710287,1710389,1710419,1726643,1726661,1815911,1843421,1843607,1909489,1909561,1909757,1909801,1909837,1977359,1977427,1977623,1977709,1977917,1977991]);
const apex=a=>{for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]};
let total=0,max=0,hot=[];
for(let [d,p,C] of out){
 const raw=C.slice(1).map((v,i)=>(v-C[i])/2);
 const R={C,b:raw.map(x=>{let l=1+4*Math.floor((x-1)/4);return l+ +(l%2!==x%2)}),target:apex(raw.slice())};
 const v=run(R,bank,40000);
 if(!v.ok)throw Error("wrong completion or over budget");
 total+=v.cnt;max=Math.max(max,v.cnt);if(R.target>1)hot.push([d,p,R.target]);
}
console.log(out.length,bank.size,total,max,hot);
```
