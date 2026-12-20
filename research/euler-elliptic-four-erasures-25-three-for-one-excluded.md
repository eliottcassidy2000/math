# The 25-lane witness cannot trade three columns for one

The [25-lane Piret trade](https://github.com/eliottcassidy2000/math/blob/a21e5263f8799222af9607a958f7fc0ac7c066b7/research/euler-elliptic-four-erasures-25-piret-two-for-one.md) trades down to [24 lanes](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md). It cannot bypass 24 by replacing three columns with one, even with a fresh CM basis.

For each triple of removals and prospective row u, a competitor with fewer than four remaining outside bits makes the row ineligible. At outside weight four, the replacement column a must satisfy u dot a=0 and v dot a=1. At weight five or more the competitor imposes no condition. Competitors initially at outside weight at least eight can be omitted: three removals leave at least five. Rank nine is necessary and sufficient for the eligible rows to furnish all nine named coordinates.

The maximum eligible ranks over replacements, across the 2300 removal triples, are {"0":1,"1":143,"2":936,"3":1010,"4":206,"5":4} (rank: count). This is a local obstruction to this move class, not an exclusion of independently designed 23-lane banks.

```js
const out=(()=>{

const L=[408,290,258,268,304,256,448,6,82,101,17,160,76,151,176,130,136,164,90,11,68,113,65,9,37];
const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=1+pc[i&(i-1)];
const p=pc.map(x=>x&1),hw=x=>pc[x&511]+pc[x>>>9&511]+pc[x>>>18];
const W=Array.from({length:512},(_,u)=>L.reduce((s,c,j)=>s|(p[u&c]<<j),0));
const limits=Array.from({length:512},(_,r)=>Array.from({length:511},(_,i)=>i+1).filter(u=>u!==r).map(u=>[u,hw(W[u]&~W[r])]).filter(x=>x[1]<=7).sort((a,b)=>a[1]-b[1]));
const z=Array.from({length:512},(_,i)=>i).filter(x=>x&&!L.includes(x)), hist={}; 
for(let j=0;j<25;j++)for(let k=j+1;k<25;k++)for(let l=k+1;l<25;l++){
const M=(1<<j)|(1<<k)|(1<<l), B=z.concat(L[j],L[k],L[l]).map(()=>new Uint16Array(9)),N=new Uint8Array(B.length), A=z.concat(L[j],L[k],L[l]);let max=0;
for(let u=1;u<512;u++){
 const D=M&~W[u], R=[];let ok=true;for(const [v,d] of limits[u]){const e=d-hw(W[v]&D);if(e<4){ok=false;break;}if(e===4)R.push(v);}
 if(!ok)continue;
 for(let i=0;i<A.length;i++)if(!R.length||(!p[A[i]&u]&&R.every(v=>p[A[i]&v]))){let v=u;const Z=B[i];for(let b=8;b>=0;b--)if(v>>b&1){if(Z[b])v^=Z[b];else{Z[b]=v;max=Math.max(max,++N[i]);break;}}}
}
hist[max]=(hist[max]??0)+1;if(max===9)return {j,k,l,a:A[N.indexOf(9)],rows:[...B[N.indexOf(9)]],hist};
}
return {hist};

})();
if(JSON.stringify(out.hist)!=="{\"0\":1,\"1\":143,\"2\":936,\"3\":1010,\"4\":206,\"5\":4}"||out.a!==undefined)throw Error("certificate");
console.log(out);
```
