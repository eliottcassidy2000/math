# A 26-lane five-erasure bank cannot have exactly one seven, eight eights, and no nines

The [five-erasure bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md) remains **26 or 27**. This excludes one entire named weight profile at 26 by two small cycle cases. In particular a 26-lane bank with no weight-nine row would have to have all nine weights eight.

Indeed, if there are b eights and 9−b sevens, total pair incidence is at least 48+2b (use binomial(d,2)≥2d−3 on 26 columns); the named pair bounds give at most 36+binomial(b,2). Thus b≥8. At b=8 both sides are 64. All columns have loads two or three, all mixed intersections are one, and all eight-eight intersections are two.

**Pin the seven-row.** Its seven columns contain six double columns and one triple: the eight outside named rows meet it exactly once. The triple pairs two distinguished eights, a,b. In the remaining 19 columns every eight has weight seven. Rows a,b have intersection one and all other pairs have intersection two. There is exactly one pair column and eighteen triples outside. That pair column must contain precisely a,b: for any outside row, the number of pair columns incident equals twice its weight minus the sum of its intersections with the other rows, here one for a,b and zero otherwise.

The triples containing a project to a simple 2-regular graph on the remaining six names: each ordinary name shares two triples with a and there is no triple containing both a and b. The same holds for b. The first graph has just two types (a six-cycle or two triangles). The second ranges over the 70 labeled simple 2-regular graphs on six names. Subtract both edge sets from twice the complete graph on the six names; fill its remainder with six distinct triangles by taking the first uncovered edge. This produces **32** fillings for the six-cycle and **12** for the two triangles. Every filling gives a named projection of weight **four**, below the required six. In fact the first detected failure is always on a weight-eight name, not on the pinned seven. The replay retains labeled fillings for a fixed representative of each first graph and is not a census modulo all remaining graph symmetries.

~~~js
const E=Array.from({length:6},()=>new Int8Array(6).fill(-1)),ed=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E[i][j]=E[j][i]=ed.push([i,j])-1;
const G=[];
function graphs(i,left,P){if(P.length===6){if(left.every(x=>x===0))G.push(P);return;}
 for(let j=i;j<ed.length;j++){const [a,b]=ed[j];if(left[a]&&left[b]){const z=left.slice();z[a]--;z[b]--;graphs(j+1,z,[...P,j]);}}
}
graphs(0,Array(6).fill(2),[]);
const T=[], by=ed.map(()=>[]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
 const e=[E[i][j],E[i][k],E[j][k]],v=(1<<i)|(1<<j)|(1<<k),t={e,v,id:T.length};T.push(t);for(const x of e)by[x].push(t);
}
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
function check(cols){
 const R=Array.from({length:9},(_,i)=>cols.reduce((s,x,j)=>s|(x>>i&1)<<j,0));
 const D=[0];for(const r of R)D.push(...D.map(w=>w^r));
 for(let i=0;i<9;i++)for(let k=1;k<512;k++)if(!(k>>i&1)&&pc(D[k]&~R[i])<6)return [i,k,pc(D[k]&~R[i])];
 return null;
}
const out=[];
for(const type of [[6],[3,3]]){
 const A=[];let start=0;for(const n of type){for(let i=0;i<n;i++)A.push(E[start+i][start+(i+1)%n]);start+=n;}
 let decomps=0,sols=[],hist={},first=null,failTypes={};
 for(const B of G){
  const deg=new Int8Array(15).fill(2);for(const x of A)deg[x]--;for(const x of B)deg[x]--;
  const base=[256+64+128,64+128,...Array.from({length:6},(_,i)=>256+(1<<i)),...A.map(e=>64+(1<<ed[e][0])+(1<<ed[e][1])),...B.map(e=>128+(1<<ed[e][0])+(1<<ed[e][1]))];
  const used=new Uint8Array(20);
  function go(P,prev=-1,choice=-1){const e=deg.findIndex(x=>x>0);if(e<0){const cols=[...base,...P];decomps++;const bad=check(cols);if(bad){hist[bad[2]]=(hist[bad[2]]??0)+1;const k=pc(bad[1])+','+String(bad[0]===8);failTypes[k]=(failTypes[k]??0)+1;first??={cols,bad};}else sols.push(cols);return;}
   for(const t of by[e])if(!used[t.id]&&(e!==prev||t.id>choice)&&t.e.every(k=>deg[k])){
    used[t.id]=1;for(const k of t.e)deg[k]--;go([...P,t.v],e,t.id);for(const k of t.e)deg[k]++;used[t.id]=0;
   }
  }go([]);
 }
 out.push({type,decomps,hist,sols,failTypes,first});
}
if(G.length!==70||String(out.map(x=>x.decomps))!=="32,12"||out.some(x=>x.sols.length||x.hist[4]!==x.decomps))throw Error("census");
console.log({graphs:G.length,out});
~~~
