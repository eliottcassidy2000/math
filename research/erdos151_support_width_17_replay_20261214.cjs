
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};

function shellSearch(L,R,target,need=null){
 const n=1+L+R.length,E=[], base=Array(n).fill(0),M=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<R.length;i++)for(let j=0;j<i;j++)if(!(R[i]&R[j]))E.push([L+1+i,L+1+j]);
 if(E.length<target)return {calls:0};
 if(E.length>=31)throw Error("mask overflow "+E.length);
 function join(A,i,j){A[i]|=1<<j;A[j]|=1<<i;}
 for(let i=0;i<L;i++)join(base,0,i+1);
 for(let i=0;i<R.length;i++)for(let j=0;j<L;j++)if(R[i]>>j&1)join(base,L+1+i,j+1);
 E.forEach(([a,b],i)=>M[a][b]=M[b][a]=i);
 const seen=new Set();let calls=0;
 function dfs(z,nedges){
   calls++;if(seen.has(z))return null;seen.add(z);
   const A=base.slice(),D=Array(R.length).fill(0);
   for(let i=0;i<E.length;i++)if(z>>i&1){const [a,b]=E[i];join(A,a,b);D[a-L-1]++;D[b-L-1]++;}
   if(need&&need.some((x,i)=>x>D[i]))return null;
   function cut(mark){
     if(nedges<=target)return null;
     for(const k of mark)if(k>=0){const w=dfs(z^(1<<k),nedges-1);if(w)return w;}
     return null;
   }
   for(let i=0;i<n;i++)for(let j=0;j<i;j++){
     let c=A[i]&A[j];
     if((A[i]>>j&1)&&c){
       const k=31-Math.clz32(c&-c);
       return cut([M[i][j],M[i][k],M[j][k]]);
     }
     if(pop(c)>=3){
       const S=[];
       for(let b=0;b<3;b++){const k=31-Math.clz32(c&-c);c&=c-1;S.push(M[i][k],M[j][k]);}
       return cut(S);
     }
   }
   if(need)for(let i=0;i<need.length;i++)if(D[i]>need[i]){
      const v=L+1+i;return cut(E.flatMap(([a,b],k)=>(z>>k&1)&&(a===v||b===v)?[k]:[]));
   }
   if(!need){
     let y=nedges-target;
     return E.filter((_,i)=>z>>i&1&&y--<=0);
   }
   if(nedges!==target)throw Error("degree total");
   return E.filter((_,i)=>z>>i&1);
 }
 const edges=dfs((1<<E.length)-1,E.length);
 return {calls,edges};
}
function extend17(mode){
 const L=mode===5?5:6, pairs=[];
 for(let i=0;i<L;i++)for(let j=0;j<i;j++)pairs.push((1<<i)|(1<<j));
 
 const w=mode===5?[8,9]:[9,10], orbit=new Set(), perms=[];
 function pp(P){
   if(P.length===L){perms.push(P);return;}
   for(let v=1;v<L;v++)if(!P.includes(v))pp([...P,v]);
 }
 pp([0]);
 const place=new Map(pairs.map((x,i)=>[x,i]));
 const maps=perms.map(A=>pairs.map(p=>place.get(A.reduce((t,v,i)=>t|((p>>i&1)<<v),0))));
 let cases=0,calls=0;

 for(let mask=0;mask<1<<pairs.length;mask++)if(w.includes(pop(mask))){
   if(orbit.has(mask))continue;
   for(const map of maps){
      let x=0;for(let j=0;j<pairs.length;j++)if(mask>>j&1)x|=1<<map[j];orbit.add(x);
   }
   const R=pairs.filter((_,i)=>mask>>i&1),t=R.length;
   const d=Array.from({length:L},(_,i)=>R.filter(b=>b>>i&1).length);
   if(mode===5){
     const C=[3,4,4,4,4].map((x,i)=>x-d[i]);
     if(C.some(x=>x<0))continue;
     for(let i=0;i<L;i++)for(let k=0;k<C[i];k++)R.push(1<<i);
     while(R.length<11)R.push(0);
     if(R.length!==11)throw Error("labels");
   }else{
     if(t===9){R.push(1);d[0]++;}
     if(d.some(x=>x>5))continue;
   }
   const q=42-L-R.reduce((a,b)=>a+pop(b),0);
   const need=mode===5?R.map(x=>5-pop(x)):null;
   const r=shellSearch(L,R,q,need);cases++;calls+=r.calls;
   if(r.edges)return {L,R,edges:r.edges,cases,calls,t};
 }
 return {L,cases,calls};
}

const exact=[extend17(5),extend17(6)];
if(exact.some(x=>x.edges)||String(exact.map(x=>x.cases))!=="4,122")throw Error("42-edge counterexample or bad split");
// Explicit lower witness: split Clebsch's vertex 0 into two adjacent vertices.
const W=Array.from({length:32},(_,i)=>i).filter(i=>!(pop(i)&1)), F=[];
for(let i=0;i<16;i++)for(let j=0;j<i;j++)if(pop(W[i]^W[j])===4)F.push([j===0&&pop(W[i])===4&&W[i]>=29?16:j,i]);
F.push([0,16]);
const A=Array(17).fill(0);
for(const [i,j] of F){A[i]|=1<<j; A[j]|=1<<i;}
if(F.length!==41)throw Error("witness count");
for(let i=0;i<17;i++)for(let j=0;j<i;j++){
 const q=pop(A[i]&A[j]);if(q>2||q&&(A[i]>>j&1))throw Error("witness invalid");
}
console.log({exact,witnessEdges:F.length});
