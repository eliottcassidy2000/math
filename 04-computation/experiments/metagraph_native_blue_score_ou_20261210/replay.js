const eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
function run(m,eps){
 const n=2*m+eps, mate=i=>i===2*m?i:i^1, idx=Array.from({length:n},()=>Array(n).fill(-1)), dir=idx.map(a=>a.slice());
 let bits=0;
 function set(i,j,b,s){idx[i][j]=idx[j][i]=b;dir[i][j]=s;dir[j][i]=-s;}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(idx[i][j]<0){
  set(i,j,bits,1);set(mate(j),mate(i),bits,1);bits++;
 }
 eq(bits,m*m+m*eps);
 const frames=[];
 function add(v){
  const path=eps?v.concat([2*m],v.slice().reverse().map(mate)):v.concat(v.slice().reverse().map(mate));
  let forced=0,on=0;
  for(let k=0;k+1<n;k++){
   const a=path[k],b=path[k+1],z=1<<idx[a][b];
   if(forced&z)eq(Boolean(on&z),dir[a][b]>0);
   forced|=z;if(dir[a][b]>0)on|=z;
  }
  const flip=(1<<bits)-1-forced, start=v[0];
  frames.push({forced,on,flip,start});
 }
 function paths(v,used){
  if(v.length===m){add(v);return;}
  for(let i=0;i<m;i++)if(!(used>>i&1))for(let s=0;s<2;s++)paths(v.concat([2*i+s]),used|(1<<i));
 }
 paths([],0);
 const scores=new Int8Array((1<<bits)*m);
 for(let b=0;b<1<<bits;b++)for(let i=0;i<m;i++){
  const v=2*i;let r=0;
  for(let w=0;w<n;w++)if(w!==v)r+=dir[v][w]*(b>>idx[v][w]&1?1:-1);
  scores[b*m+i]=r;
 }
 let inc=0, ss=0, sq=0, prod=0, root=0;
 for(let b=0;b<1<<bits;b++)for(const f of frames)if((b&f.forced)===f.on){
  const out=b^f.flip;inc++;
  for(let i=0;i<m;i++){
   const z=scores[b*m+i],w=scores[out*m+i],jump=-w-z;
   eq(jump,i===(f.start>>1)?(f.start%2?2:-2):0);
   if(i===0){ss+=z*z;sq+=jump*jump;prod-=z*w;if(f.start<2)root++;}
  }
 }
 eq(root*m,inc);eq(ss*m,inc*(m*(n-3)+2));eq(sq*m,4*inc);eq(2*(ss-prod),sq);
 console.log({m,eps,boards:1<<bits,inc,tagScoreSecondMomentNumerator:ss,tagStepSecondMomentNumerator:sq});
}
for(const m of [2,3,4])run(m,0);
for(const m of [2,3])run(m,1);