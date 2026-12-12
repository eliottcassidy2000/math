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

// Exhaust the Frobenius-equivariant graphs on two 2-orbits and one 3-orbit.
// Weight the normalization using a geometric finite field point count Q+1 per fixed vertex.
const v=[1,0,3,2,5,6,4];
const es=[], index=new Map();
for(let a=0;a<v.length;a++)for(let b=a+1;b<v.length;b++){index.set(a*10+b,es.length);es.push([a,b]);}
const perm=es.map(([a,b])=>index.get(Math.min(v[a],v[b])*10+Math.max(v[a],v[b])));
const orbit=[],seen=new Set();
for(let i=0;i<es.length;i++)if(!seen.has(i)){const o=[];for(let j=i;!seen.has(j);j=perm[j]){seen.add(j);o.push(j);}orbit.push(o);}
let checked=0,inverted=0;
for(let mask=0;mask<2**orbit.length;mask++){
 const E=orbit.flatMap((o,i)=>(mask>>i&1)?o:[]);
 if(E.length<6)continue;
 const anchored=new Set([0]);
 for(const x of anchored)for(const j of E){const [a,b]=es[j];if(a===x)anchored.add(b);if(b===x)anchored.add(a);}
 if(anchored.size!==v.length)continue;
 let f=v.map((_,j)=>j);
 for(let m=1;m<=12;m++){
   f=f.map(j=>v[j]);const fixed=f.filter((a,i)=>a===i).length,Q=2**m;
   let signed=0, raw=Q*fixed+fixed, avail=fixed>0;
   for(const j of E){const [a,b]=es[j];
     if(f[a]===a&&f[b]===b){raw-=1;signed+=1;}
     if(f[a]===b&&f[b]===a){raw+=1;signed-=1;inverted++;avail=true;}
   }
   const orbitAvail=([2,2,3].some(d=>m%d===0)||orbit.some((o,i)=>(mask>>i&1)&&m%o.length===0));
   if(raw!==(Q+1)*fixed-signed||avail!==orbitAvail)throw Error([mask,m,raw,avail,orbitAvail]);
   checked++;
 }
}
console.log({vertexCount:v.length,edgeOrbits:orbit.length,checked,inverted});
