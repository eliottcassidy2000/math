console.log(JSON.stringify((()=>{
// Enumerate exact divisor records and certify the shallow-layer inequality by rational logs.
const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const limit=10n**24n, scale=10n**25n;
const B=new Map;let total=0;
function add(n,i,a,d,v){
 total++;
 if(!B.has(d)||n<B.get(d).n)B.set(d,{n,v,d});
 if(i===ps.length)return;
 let x=n;const p=BigInt(ps[i]);
 for(let j=1;j<=a;j++){x*=p;if(x>limit)break;add(x,i+1,j,d*(j+1),[...v,j]);}
}
const ceil=(x,y)=>(x+y-1n)/y;
const logs=new Map;
function log(a,b=1){
 const key=a+','+b;if(logs.has(key))return logs.get(key);
 const x=BigInt(a-b),y=BigInt(a+b);
 let xd=x,yd=y,l=0n,h=0n;
 for(let k=1n;k<1200n;k+=2n){const n=2n*scale*xd,den=k*yd;l+=n/den;h+=ceil(n,den);xd*=x*x;yd*=y*y;}
 h+=ceil(2n*scale*xd*y*y,1201n*yd*(y*y-x*x));
 logs.set(key,[l,h]);return [l,h];
}
add(1n,0,100,1,[]);let R=0;
if(ps.reduce((a,b)=>a*BigInt(b),1n)<=limit)throw Error("prime table");
const records=[...B.values()].sort((a,b)=>a.n<b.n?-1:1).filter(o=>o.d>R&&(R=o.d));

const maxJ=32, Q=10n**30n;
function ivlog(a,b,up){
 if(a===b)return 0n;
 let x=a-b,y=a+b,v=x,w=y,z=0n;
 for(let j=1n;j<=151n;j+=2n){
  const m=2n*Q*v,d=w*j;
  z+=up?ceil(m,d):m/d;
  v*=x*x;w*=y*y;
 }
 if(up)z+=ceil(2n*Q*v*y*y,153n*w*(y*y-x*x));
 return z;
}
function qroot(p){
 let a=0n,b=Q;
 while(b-a>1n){let m=(a+b)>>1n;if(BigInt(p)*m**4n<=Q**4n)a=m;else b=m;}
 return [a,b];
}
const needed=ps.map((p,i)=>Math.max(1,...records.map(r=>(r.v[i]||0)+1)));
const lookup=Array.from({length:maxJ+1},()=>[]);
for(const [i,p] of ps.entries()){
 const [l,u]=qroot(p);let x=Q,y=Q;
 for(let s=0;s<=maxJ;s++){
  let z=Q,w=Q,A=Q,B=Q;
  const here=[null];lookup[s][i]=here;
  for(let k=1;k<=needed[i];k++){
   z=z*x/Q;w=ceil(w*y,Q);
   const L=ivlog(B+z,B,false),U=ivlog(A+w,A,true);
   const r=log(p);
   here[k]=[L*scale/r[1],ceil(U*scale,r[0])];
   A+=z;B+=w;
  }
  x=x*l/Q;y=ceil(y*u,Q);
 }
}
const groups={strongFirst:0,strongOther:0,priced:0,unclassified:0,otherResc:0,nonrescInvisible:0};
const witnesses=[];
for(const r of records){
 const {v}=r;
 if(v.length===0){groups.priced++;continue;}
 const h=v.length,resc=h>=2&&v[h-2]===1&&v[h-1]===1;
 let direct=null, wider=null, lo=null,hi=null, feasible=null;
 const pairs=[];
 for(let i=0;i<=h;i++)for(let j=0;j<h;j++)if(i!==j){
  const k=(v[i]||0)+1,l=v[j];
  pairs.push({i,j,k,l});
  if(i<j&&BigInt(ps[i])**BigInt(k)<BigInt(ps[j])**BigInt(l))direct={i,j,k,l};
  if(i>j&&lookup[0][i][k][0]>lookup[0][j][l][1])wider={i,j,k,l};
 }
 if(wider){if(resc)groups.strongFirst++;else groups.nonrescInvisible++;continue;}
 if(direct){if(resc){groups.strongOther++;witnesses.push([String(r.n),'endpoint',direct]);}else groups.nonrescInvisible++;continue;}
 for(let s=0;s<=maxJ;s++){
  let maxL=0n,maxU=0n,minL=null,minU=null;
  for(let i=0;i<=h;i++){
   const [l,u]=lookup[s][i][(v[i]||0)+1];
   if(l>maxL)maxL=l;if(u>maxU)maxU=u;
  }
  for(let j=0;j<h;j++){
   const [l,u]=lookup[s][j][v[j]];
   if(minL===null||l<minL)minL=l;if(minU===null||u<minU)minU=u;
  }
  if(maxU<minL&&feasible===null)feasible=s;
  for(const a of pairs){
   const {i,j,k,l}=a;
   if(lookup[s][i][k][0]>lookup[s][j][l][1]){
    if(i<j&&(lo===null||s>lo[0]))lo=[s,a];
    if(i>j&&(hi===null||s<hi[0]))hi=[s,a];
   }
  }
 }
 if(feasible!==null){groups.priced++;continue;}
 if(lo&&hi&&lo[0]>=hi[0]){
  if(resc){groups.strongOther++;witnesses.push([String(r.n),'two bounds',lo,hi]);}else groups.nonrescInvisible++;
  continue;
 }
 groups.unclassified++;witnesses.push([String(r.n),'open']);
}
return {groups,witnesses,total,records:records.length};

})(),null,2));
