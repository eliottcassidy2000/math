// Exact bounded-core scan on {2,3,5,7}; no external libraries.
function scan(max){
const P=[2,3,5],dims=[5,4,3],stride=[1,5,20],N=60,r=7;
const C=Array.from({length:N},(_,i)=>stride.map((d,j)=>Math.floor(i/d)%dims[j]));
function basis(d){
 let n=d,idx=0;
 for(let j=0;j<3;j++){let e=0;while(n%P[j]===0){n/=P[j];e++}
 if(e+1>=dims[j])return null;idx+=e*stride[j];}
 if(n!==1)return null;const terms=[];
 for(let m=0;m<8;m++){let i=idx,w=d;for(let j=0;j<3;j++)if(m>>j&1){i+=stride[j];w=-w;}terms.push([i,w]);}
 return {d,terms};
}
const A=new Int16Array(N),D=new Int16Array(N),Z=new Int16Array(N);
const add=(a,b,s)=>{for(const [i,w] of b.terms)a[i]+=w*s};
const abs=a=>a.reduce((v,w)=>v+Math.abs(w),0);
function cost(){
 let result=0;
 for(let i=0;i<N;i++)Z[i]=-A[i]-D[i];
 for(let j=0;j<3;j++)for(let i=0;i<N;i++){
  const a=[A,Z,D][j],w=a[i],p=j===0?0:j===1?A[i]:A[i]+Z[i];let m=Math.abs(p)+Math.abs(p+w);
  for(let d=0;d<3;d++){let q=0;for(let h=1;h<=C[i][d];h++)q+=a[i-h*stride[d]];m=Math.max(m,Math.abs(q)+Math.abs(q+w));}
  result+=m;if(result>max)return result;
 }
 return result;
}
const maxBlock=max/2, hist={}, witness={}, addresses=[], stats={charts:0,visited:0,leaves:0,valid:0};
for(let d=1;8*r*d<=maxBlock;d++){const b=basis(d);if(b)addresses.push(b);}
const dc=[];
function high(j,first){
 if(j<addresses.length){
   const b=addresses[j], lim=Math.floor(maxBlock/(8*r*b.d));
   for(let n=first?0:-lim;n<=lim;n++){add(D,b,r*n);dc.push(n);high(j+1,first&&n===0);dc.pop();add(D,b,-r*n);}
   return;
 }
 const mass=abs(D);
 if(first||mass>maxBlock)return;
 const cap=maxBlock-mass, specs=[];
 for(let d=Math.floor(cap/8);d>=1;d--){const b=basis(d);if(b)specs.push(b);}
 const end=specs.map(()=>[]),last=Array(N).fill(-1),co=[];
 specs.forEach((b,j)=>b.terms.forEach(([i])=>{last[i]=j}));
 last.forEach((j,i)=>{if(j>=0)end[j].push(i);});stats.charts++;
 function low(j,done){
  if(done>cap)return;
  stats.visited++;
  if(j===specs.length){
   stats.leaves++;const s=cost();
   if(s<=max){stats.valid++;hist[s]=(hist[s]||0)+1;if(!witness[s])witness[s]={high:addresses.map((b,i)=>[b.d,dc[i]]).filter(x=>x[1]),low:specs.map((b,i)=>[b.d,co[i]]).filter(x=>x[1])};}
   return;
  }
  const b=specs[j],lim=Math.floor(cap/(8*b.d));add(A,b,-lim);
  for(let c=-lim;c<=lim;c++){co.push(c);let x=done;for(const i of end[j])x+=Math.abs(A[i]);low(j+1,x);co.pop();if(c<lim)add(A,b,1);}
  add(A,b,-lim);
 }
 low(0,0);
}
high(0,true);
return {max,stats,hist,witness,highAddresses:addresses.map(b=>b.d)};
}

const first=scan(266), all=scan(310);
const eighths=s=>Object.entries(s.hist).filter(([n])=>Number(n)%4===2);
if(JSON.stringify(eighths(first))!==JSON.stringify([["266",1]]) || first.stats.leaves!==2459) throw Error("first-eighth cross-check");
const expected=[["266",1],["278",4],["286",4],["290",1],["298",4],["302",2],["306",3]];
if(JSON.stringify(eighths(all))!==JSON.stringify(expected) || all.stats.leaves!==11995 || all.stats.valid!==1857 || all.hist[310]) throw Error(JSON.stringify(all));
console.log(JSON.stringify({first:first.stats,through155:all.stats,eighths:eighths(all)},null,2));
