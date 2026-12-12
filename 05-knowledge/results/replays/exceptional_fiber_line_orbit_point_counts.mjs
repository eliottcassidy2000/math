// Exact incidence and point counts for line arrangements before contraction.
const cases=[{n:6,poly:0x43,D:[2,3]},{n:12,poly:0x1053,D:[2,3,3,4]},{n:12,poly:0x1053,D:[3,4,6]}];
for(const {n,poly,D} of cases){
 const Q=1<<n, mask=Q-1;
 const times=new Set();let a=1;
 for(let i=0;i<Q-1;i++){if(times.has(a))throw Error("not primitive");times.add(a);a<<=1;if(a&Q)a^=poly;}
 if(a!==1||times.size!==Q-1||times.has(0))throw Error("bad field");
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&Q)a^=poly;}return r&mask;}
 const F=(t,m=1)=>{while(m--)t=mul(t,t);return t;};
 const selected=new Set(), lines=[];
 for(let i=0;i<D.length;i++){
  const d=D[i];let found=false;
  for(let t=0;t<Q;t++){
   if(selected.has(t))continue;
   const O=[t];for(let x=F(t);x!==t;x=F(x))O.push(x);
   if(O.length!==d)continue;
   found=true;for(const t of O){selected.add(t);lines.push({t,i,d});}break;
  }
  if(!found)throw Error("not enough orbits");
 }
 const pos=new Map();
 for(let a=0;a<lines.length;a++)for(let b=a+1;b<lines.length;b++){
  const t=lines[a].t,u=lines[b].t;
  const k=[mul(t,u),t^u].join(":");
  if(pos.has(k))throw Error("triple concurrency");
  pos.set(k,[lines[a].i,lines[b].i]);
 }
 let points=0, degrees=0;
 for(let m=1;m<=n;m++)if(n%m===0){
  const K=Array.from({length:Q},(_,i)=>i).filter(t=>F(t,m)===t);
  if(K.length!==2**m)throw Error("bad subfield");
  const seen=new Set();
  const Dm=D.filter(d=>m%d===0);
  for(const {t,i,d} of lines)if(m%d===0){
   if(F(t,m)!==t)throw Error("bad component degree");
   seen.add("infty:"+t);
   for(const y of K){
    const x=mul(t,y)^mul(t,t), p=x+":"+y, at=pos.get(p);
    // Same-orbit nodes were blown up: the two strict transforms retain separate points.
    seen.add(at&&at[0]===at[1]?t+"@"+p:p);
   }
  }
  let v=Dm.reduce((a,b)=>a+b,0), edges=0;
  for(let a=0;a<Dm.length;a++)for(let b=a+1;b<Dm.length;b++)edges+=Dm[a]*Dm[b];
  if(seen.size!==K.length*v+v-edges||Boolean(seen.size)!==Boolean(Dm.length))throw Error("incorrect count "+m);
  points+=seen.size;degrees++;
 }
 console.log({n,D,lines:lines.length,geometricPairs:pos.size,degrees,points});
}
