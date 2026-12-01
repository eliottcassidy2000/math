// Run with node replay.js. No packages required.
const assert=(x,m)=>{if(!x)throw Error(m??"failed")};
const log=console.log;
const N=125,pairs=[];
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)pairs.push([a,b]);
const mod=(x,p)=>(x%p+p)%p;
const seed=(i,j)=>i!==j&&((i===0&&j===1)?false:(i===1&&j===0)?true:mod(j-i,5)<3);
const scores=Array.from({length:5},(_,i)=>[0,1,2,3,4].filter(j=>seed(i,j)).length);
assert(scores.join()==="1,3,2,2,2");
assert(new Set([2,3,4].map(i=>""+Number(seed(i,0))+Number(seed(i,1)))).size===3);
for(let mask=1;mask<31;mask++){
 const inside=[0,1,2,3,4].filter(x=>mask>>x&1);
 if(inside.length<2)continue;
 const bad=[0,1,2,3,4].filter(x=>!(mask>>x&1));
 assert(bad.some(x=>inside.some(i=>seed(x,i))&&inside.some(i=>!seed(x,i))),"module");
}
const xyz=i=>[Math.floor(i/25),Math.floor(i/5)%5,i%5];
const q=new Map();
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 const x=xyz(i),y=xyz(j),d=x.findIndex((a,k)=>a!==y[k]);q.set(i*N+j,Number(seed(x[d],y[d])));
}
assert(q.size===7750);
const affine=(alt)=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{
 const [x,y,z]=xyz(i),[a,b,c]=xyz(j);
 return Number(mod(alt?c-z-(x*b-y*a):z+c-a*x-b*y,5)===0);
}));
function verifyC(C,diag){
 assert(C.reduce((a,r,i)=>a+r[i],0)===diag);
 for(let i=0;i<N;i++){
  assert(C[i].reduce((a,b)=>a+b,0)===25);
  for(let j=0;j<N;j++){
   assert(C[i][j]===C[j][i]);
   const dot=C[i].reduce((s,a,k)=>s+a*C[j][k],0);
   assert(dot===(i===j?25:Math.floor(i/5)===Math.floor(j/5)?0:5));
  }
 }
}
verifyC(affine(false),25);verifyC(affine(true),125);
const K=Array.from({length:50},(_,i)=>Array.from({length:50},(_,j)=>i===j?10:
 (i/10|0)!==(j/10|0)?1:pairs[i%10].every(x=>!pairs[j%10].includes(x))?5:0));
function profile(M,p,prec){
 let m=p**prec,a=M.map(r=>r.slice()),counts=[];
 const rem=x=>mod(x,m);
 function inv(a){let b=m,x=1,y=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}assert(a===1);return rem(x);}
 for(let k=0;k<prec;k++){
  let r=0;a=a.map(row=>row.map(rem));
  while(a.length&&a[0].length){
   const i=a.findIndex(row=>row.some(x=>x%p));if(i<0)break;
   const j=a[i].findIndex(x=>x%p);
   [a[0],a[i]]=[a[i],a[0]];
   for(const row of a)[row[0],row[j]]=[row[j],row[0]];
   const u=inv(a[0][0]), base=a.shift();
   a=a.map(row=>row.slice(1).map((x,h)=>rem(x-rem(row[0]*u)*base[h+1])));
   r++;
  }
  counts.push(r);m/=p;a=a.map(row=>row.map(x=>{assert(x%p===0);return x/p;}));
 }
 return counts;
}
for(let i=0;i<50;i++){
 assert(K[i].reduce((a,b)=>a+b)===65);
 for(let j=0;j<50;j++)assert(K[i].reduce((a,b,l)=>a+b*K[l][j],0)===15*K[i][j]+65);
}
for(const [p,prec,count,next,wilson] of [[5,4,5,25,1],[13,4,29,1,4],[563,2,30,0,290]]){
 const v=profile(K,p,prec);assert(v[0]===count&&v[1]===next&&v.slice(2).every(x=>x===0));
 let w=1n,P=BigInt(p);for(let n=2n;n<P;n++)w=w*n%(P**3n);
 assert((w+1n)%(P**2n)===0n&&Number((w+1n)/(P**2n)%P)===wilson);
 log(p,"50-address valuation counts",v,"Wilson next digit",wilson);
}
assert(profile(affine(false),5,4).join()==="35,56,10,0");
const allowed=[];
for(let h=0;h<=110;h++)if((2*(125+2*h)-50)%15===0)allowed.push(h);
assert(allowed.join()==="10,25,40,55,70,85,100");
// The marked Z/13 supports of size four with each ordered difference once.
const supports=[];
for(let a=0;a<13;a++)for(let b=a+1;b<13;b++)for(let c=b+1;c<13;c++)for(let d=c+1;d<13;d++){
 const A=[a,b,c,d],D=new Set(A.flatMap(u=>A.filter(v=>u!==v).map(v=>mod(v-u,13))));
 if(D.size===12)supports.push(A.join());
}
const orbit=new Set();for(let a=1;a<13;a++)for(let b=0;b<13;b++)orbit.add([0,1,3,9].map(x=>mod(a*x+b,13)).sort((u,v)=>u-v).join());
assert(supports.length===52&&supports.every(x=>orbit.has(x))&&orbit.size===52);
log("125-address tournament:",q.size,"arcs; dot/alternating diagonals 25/125; paired triple survivors",allowed);
// Petersen is the smaller physical test with a unit eigenvalue gap and
// a collision of its principal eigenvalue with -2 in characteristic five.
function smallProjector(lowerStep){
 const p=5, l=Array.from({length:2},()=>Array.from({length:2},()=>Array(p).fill(0)));
 function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
 const add=(i,j,e)=>{for(let k=0;k<=e;k++)l[i][j][k]=mod(l[i][j][k]+choose(e,k),p);};
 for(const e of [1,4])add(0,0,e);
 for(const e of [lowerStep,5-lowerStep])add(1,1,e);
 add(0,1,0);add(1,0,0);
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){
  l[i][j][0]=mod(l[i][j][0]+(i===j?2:0),p);
  l[i][j][4]=mod(l[i][j][4]+2,p); // inverse of 3 modulo 5
  l[i][j]=l[i][j].map(x=>mod(2*x,p));
 }
 return l.every((r,i)=>r.every((pol,j)=>pol.every((v,k)=>{
  let s=0;for(let z=0;z<2;z++)for(let a=0;a<=k;a++)s+=l[i][z][a]*l[z][j][k-a];
  return mod(s,p)===v;
 })));
}
assert(smallProjector(2)&&!smallProjector(1));
log("Petersen order-5 phase sanity check: passes; aligned twin pentagons fail");
