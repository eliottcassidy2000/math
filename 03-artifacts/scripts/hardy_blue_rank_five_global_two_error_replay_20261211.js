// Exhaustive two-error marked rank-five circuit banks of physical order at most 32.
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const bit=x=>31-Math.clz32(x&-x);
function graphs(ds,fn){
 const n=ds.length,A=Array(n).fill(0),r=ds.slice();
 function stage(i){if(i===n){fn(A.slice());return;}
  if(r[i]<0)return;
  let cells=new Map();
  for(let j=i+1;j<n;j++)if(r[j]>0){
   let key=ds[j]*1024+A[j];
   if(!cells.has(key))cells.set(key,[]);
   cells.get(key).push(j);
  }
  const cs=[...cells.values()],k=r[i];
  function take(q,left,mask){
   if(q===cs.length){if(left!==0)return;
    const prev=A[i];A[i]|=mask;r[i]=0;
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]|=1<<i;r[j]--;}
    stage(i+1);
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]^=1<<i;r[j]++;}
    r[i]=k;A[i]=prev;return;}
   let a=cs[q];
   for(let m=0,j=0;j<=Math.min(left,a.length);j++){take(q+1,left-j,mask|m);m|=1<<a[j];}
  }
  take(0,k,0);
 }
 stage(0);
}
function connected(A,s){let Q=s&-s,V=Q;while(Q){let i=bit(Q);Q&=Q-1;let R=A[i]&s&~V;V|=R;Q|=R;}return V===s;}
// Return the induced connected cycles in cycle-space coordinates.
// Restriction to the edges outside a spanning tree is an isomorphism.
function induced(A){
 const n=A.length,S=(1<<n)-1;if(!connected(A,S))return null;
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
 const par=Array.from({length:n},(_,i)=>i);
 function find(x){return par[x]===x?x:find(par[x]);}
 const C=[];
 for(const [i,j] of E){const u=find(i),v=find(j);if(u===v)C.push([i,j]);else par[u]=v;}
 const R=[];
 for(let s=1;s<=S;s++){
  if(pop(s)<3)continue;
  let legal=true;for(let x=s;x;x&=x-1)if(pop(A[bit(x)]&s)!==2){legal=false;break;}
  if(!legal||!connected(A,s))continue;
  let c=0;C.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)c|=1<<k;});
  if(!c||R.some(([j])=>j===c))throw Error("cycle coordinate map");
  let m=0;E.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)m|=1<<k;});R.push([c,m]);
 }
 return {R,E,beta:C.length};
}
function exhaustive(){
 const cases=[
 [Array(8).fill(3),24,"8 cubic"],
 [[2,...Array(8).fill(3)],28,"9 with degree two"],
 [Array(10).fill(3),30,"10 cubic"],
 [[2,2,...Array(8).fill(3)],32,"10 with two degree-two marks"],
 [[1,...Array(9).fill(3)],32,"10 with a leaf"],
 ];
 const stats=[], winners=[];
 for(const [ds,price,label] of cases){
  let total=0,conn=0,passes=0,maxLow=0;
  graphs(ds,A=>{
   total++;
   const g=induced(A);if(!g)return;conn++;
   const p=ds[0]===2&&ds[1]===2&&(A[0]&2)?30:price;
   const {R,E,beta}=g;
   if(beta!==5&&beta!==6)throw Error("cycle dimension");
   // All possible rank-five spans: the cycle space, or one of 63 hyperplanes.
   for(let w=beta===5?0:1;w<(beta===5?1:1<<beta);w++){
    const rows=R.filter(([c])=>!(pop(c&w)&1)),values=[];
    for(let x=1;x<1<<beta;x++)if(!w||!(x>>(31-Math.clz32(w))&1))
      values.push([x,rows.reduce((t,[c])=>t+(pop(c&x)&1),0)]);
    if(values.length!==31)throw Error("dual representatives");
    const d=Math.min(...values.map(([,v])=>v));
    if(p<=30)maxLow=Math.max(maxLow,d);
    if(d<5)continue;passes++;
    // A weight-five word through each read makes every read mandatory.
    const essential=rows.filter(([c])=>values.some(([x,v])=>v===5&&(pop(c&x)&1))).length;
    const profile=Array(rows.length+1).fill(0);for(const [,v] of values)profile[v]++;
    winners.push({p,d,reads:rows.length,essential,profile,E,masks:rows.map(([,m])=>m)});
   }
  });
  stats.push({label,total,conn,passes,maxLow});
 }
 return {stats,winners};
}
const out=exhaustive();
if(JSON.stringify(out.stats.map(o=>[o.total,o.conn,o.passes,o.maxLow]))!==JSON.stringify([[25,24,0,4],[30,29,0,4],[256,250,0,4],[290,282,3,4],[30,29,0,0]]))
 throw Error(JSON.stringify(out.stats));
if(out.winners.length!==3||out.winners.some(w=>w.p!==32||w.d!==5||w.reads!==14||w.essential!==14))throw Error(JSON.stringify(out.winners));
console.log(JSON.stringify(out,null,2));
