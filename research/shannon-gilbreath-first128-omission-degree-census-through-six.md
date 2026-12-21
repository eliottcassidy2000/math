# Literal degree census through six omissions
First 128 actual prime prefixes, all masks of up to six omissions among the next 16 sites. Pure means all proper masks are binary through the common horizon. No skip-matching bound enters.
```json
[{"tapes":128,"fail":0,"pure":0,"delayed":0,"deg":{},"H":{}},{"tapes":2048,"fail":13,"pure":13,"delayed":0,"deg":{"1":13},"H":{"2":13}},{"tapes":15360,"fail":214,"pure":38,"delayed":12,"deg":{"2":38},"H":{"2":17,"3":8,"4":13}},{"tapes":71680,"fail":1570,"pure":72,"delayed":17,"deg":{"2":13,"3":59},"H":{"2":58,"3":14}},{"tapes":232960,"fail":7172,"pure":247,"delayed":10,"deg":{"3":13,"4":234},"H":{"2":178,"3":48,"5":19,"6":2}},{"tapes":559104,"fail":22390,"pure":233,"delayed":34,"deg":{"4":47,"5":186},"H":{"2":122,"3":77,"4":1,"5":19,"6":14}},{"tapes":1025024,"fail":51366,"pure":163,"delayed":2,"deg":{"6":163},"H":{"2":101,"3":43,"4":13,"6":6}}]
```
Replay:
```js
function scan(Q=128,H=16,K=6){
const P=[];for(let x=3;P.length<=Q+H;x+=2)if(P.every(p=>x%p))P.push(x);
let E=new Int16Array(Q+H+1),L=0;
function add(A,L,x){for(let i=0;i<L;i++){let d=A[i];A[i]=x;x=Math.abs(x-d)}A[L]=x;return x;}
const bufs=Array.from({length:H+1},()=>new Int16Array(Q+H+1)),f=new Uint8Array(1<<H),vals=new Uint8Array((1<<H)*H),trace=new Uint8Array(H),cnt=Array.from({length:K+1},()=>({tapes:0,fail:0,pure:0,delayed:0,deg:{},H:{},minExample:null}));let allExamples=[];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let n=0;n<Q;n++){
 if(n){add(E,L++,(P[n]-P[n-1])/2);}
 f.fill(0);trace.fill(0);
 function dfs(i,del,m,last,A,L,first){
  if(i===H){cnt[del].tapes++;if(first){f[m]=first;cnt[del].fail++;}vals.set(trace,m*H);return;}
  let B=bufs[i],x=(P[n+i+1]-P[n+last])/2;for(let j=0;j<L;j++){let y=A[j];B[j]=x;x=Math.abs(x-y);}B[L]=x;trace[i]=x;dfs(i+1,del,m,i+1,B,L+1,first||(x>1?i+1:0));
  if(del<K){trace[i]=255;dfs(i+1,del+1,m|1<<i,last,A,L,first);}
 }
 dfs(0,0,0,0,E,L,0);
 for(let m=1;m<1<<H;m++)if(f[m]){let k=pop(m),pure=true;for(let u=(m-1)&m;u;u=(u-1)&m)if(f[u]){pure=false;break;}if(!pure)continue;
 let row=cnt[k];row.pure++;let hit=f[m]-1,delay=hit>0&&!(m>>(hit-1)&1);if(delay)row.delayed++;let pos=[];for(let j=0;j<H;j++)if(m>>j&1)pos.push(j);let v=Array.from({length:1<<k},(_,a)=>{let u=0;for(let j=0;j<k;j++)if(a>>j&1)u|=1<<pos[j];return vals[u*H+hit]});let c=v.slice();for(let j=0;j<k;j++)for(let a=0;a<1<<k;a++)if(a>>j&1)c[a]-=c[a^(1<<j)];let d=0;for(let a=0;a<c.length;a++)if(c[a])d=Math.max(d,pop(a));row.deg[d]=(row.deg[d]||0)+1;let z=v.at(-1);row.H[z]=(row.H[z]||0)+1;let example={p:P[n],om:pos.map(j=>P[n+j+1]),hit:P[n+hit+1],d,z,cTop:c.at(-1),v};if(!row.minExample||d<row.minExample.d)row.minExample=example;if(k>=5&&d<=Math.ceil(k/2))allExamples.push(example);
 }
}
return {Q,H,K,cnt,allExamples};}
const R=scan(128,16,6);if(R.cnt[6].pure!==163||R.cnt[6].deg[6]!==163||R.cnt[5].pure!==233||R.cnt[5].deg[4]!==47)throw Error("census");
```
Independent universal result: [degree at leastfour for pure six-omission integer tapes](https://github.com/eliottcassidy2000/math/blob/9b74545257016601b0ad785cc036eb9baec21ae3/research/shannon-gilbreath-omission-filtered-square-rank-universal-six-cubic-obstruction.md). The literal prime census is not a proof of the infinite conjecture.