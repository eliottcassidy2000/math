// Exact audit of the D4-invariant 40-line theorem on the 8x8 board.
const n=8,N=n*n;
const v=[...Array(N).keys()], coords=k=>[k>>3,k&7];
const lines=[];
for(let i=0;i<n;i++)for(const type of [0,1])lines.push(v.filter(k=>coords(k)[type]===i));
for(let i=0;i<2*n-1;i++)for(const type of [0,1])lines.push(v.filter(k=>{
  const [x,y]=coords(k);return x+(type?7-y:y)===i;
}));
const key=a=>a.slice().sort((a,b)=>a-b).join(",");
const keys=lines.map(key), D=[],used=new Set();
for(let i=0;i<lines.length;i++)if(!used.has(i)){
 const group=new Set();
 for(const swap of [false,true])for(const a of [false,true])for(const b of [false,true])
   group.add(keys.indexOf(key(lines[i].map(k=>{
     let [x,y]=coords(k); if(swap)[x,y]=[y,x]; return (a?7-x:x)*8+(b?7-y:y);
   }))));
 D.push([...group]);for(const t of group)used.add(t);
}
function rank(ix,p){
 const B=[],mod=x=>(x%p+p)%p;
 let r=0;
 for(const i of ix){
   const row=Array(N).fill(0);for(const x of lines[i])row[x]=1;
   for(let j=0;j<N;j++)if(row[j]){
     if(!B[j]){B[j]=row;r++;break;}
     let a=row[j],b=B[j][j];
     for(let t=j;t<N;t++)row[t]=mod(b*row[t]-a*B[j][t]);
   }
 }
 return r;
}
const ans={};
for(const p of [2,3,5,7,11,101]){
 if(rank(lines.map((_,i)=>i),p)!==39)throw Error(p);
 let min=lines.length,ok=[];
 for(let S=0;S<1<<D.length;S++){
   const F=D.flatMap((a,j)=>S>>j&1?a:[]);
   if(F.length>min||F.length<39||rank(F,p)!==39)continue;
   if(F.length<min){min=F.length;ok=[];}
   ok.push(D.map((_,j)=>j).filter(j=>!(S>>j&1)));
 }
 if(min!==40)throw Error(JSON.stringify({p,min}));
 if(JSON.stringify(ok.sort())!==JSON.stringify(
  [0,1,2,3].filter(i=>(7-2*i)%p!==0).map(i=>[i,11]).sort()))
   throw Error(JSON.stringify({p,ok}));
 ans[p]=ok;
}
console.log(ans);

// Exhaustive for two adjacent invisible intervals of sizes 12 or 16.
if(process.argv.includes("--small-ghost-pairs")){
 const adj=(a,b)=>Math.abs((a>>3)-(b>>3))*Math.abs((a&7)-(b&7))===2;
 const N=v.map(x=>v.filter(y=>adj(x,y)));
 const trans=[];
 for(let a=0;a<5;a++)for(let b=0;b<5;b++){
   let L=0,H=0;for(const o of [26,19,25,16,11,2,8,1]){
     let j=o+8*a+b;if(j<32)L|=1<<j;else H|=1<<(j-32);
   }
   trans.push([L,H]);
 }
 function pop(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
 let L=0,H=0;const ghosts=[];
 for(let j=1;j<1<<25;j++){
   const [a,b]=trans[31-Math.clz32(j&-j)];L^=a;H^=b;
   const w=pop(L)+pop(H);
   if((w!==12&&w!==16)||pop(L&0x55aa55aa)+pop(H&0x55aa55aa)!==w/2)continue;
   const has=x=>x<32?L>>>x&1:H>>>(x-32)&1;
   const Q=[v.find(has)], seen=new Set(Q);
   for(let k=0;k<Q.length;k++)for(const y of N[Q[k]])if(has(y)&&!seen.has(y)){seen.add(y);Q.push(y);}
   if(Q.length!==w)continue;
   const J=Q.map(x=>N[x].filter(has).map(y=>Q.indexOf(y)));
   if(J.filter(a=>a.length===1).length>2)continue;
   const ends=new Set();
   function dfs(s,x,mask,t){
     if(t===w){ends.add(64*Q[s]+Q[x]);return;}
     for(const y of J[x])if(!(mask>>y&1))dfs(s,y,mask|1<<y,t+1);
   }
   for(let k=0;k<w;k++)dfs(k,k,1<<k,1);
   if(ends.size)ghosts.push({L,H,w,ends:[...ends]});
 }
 const tally={};let possible=0;
 for(let i=0;i<ghosts.length;i++)for(let j=i+1;j<ghosts.length;j++){
   const A=ghosts[i],B=ghosts[j],l=A.L|B.L,h=A.H|B.H;
   if(A.L&B.L||A.H&B.H)continue;
   const k=[A.w,B.w].sort().join("+");tally[k]??=[0,0]; tally[k][0]++;
   const C=v.filter(x=>x<32?!(l>>>x&1):!(h>>>(x-32)&1));
   const deg=C.map(x=>N[x].filter(y=>C.includes(y)).length);
   if(deg.some(d=>d===0)||deg.filter(d=>d===1).length>2)continue;
   tally[k][1]++;
   const leaves=C.filter((_,i)=>deg[i]===1);
   for(const a of A.ends)for(const b of B.ends)if(adj(a&63,b>>6))
     for(const s of C)if(adj(s,b&63))for(const t of C)if(t!==s&&adj(t,a>>6)&&leaves.every(x=>x===s||x===t))possible++;
 }
 if(possible!==0||ghosts.length!==278)throw Error(JSON.stringify({possible,ghosts:ghosts.length}));
 console.log(tally);
}
