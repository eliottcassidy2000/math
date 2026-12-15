'use strict';
// Exact, finite prime replay. Cost counters record absolute-difference updates only.

// N includes 2. Depth 1 is the raw odd-prime half-gap seed.
function run(N,L, B=32768,H=256){
  if(B<H)throw Error('blocks must be at least the horizon');
  const sieve=new Uint8Array((L>>1)+1),p=new Uint32Array(N);
  for(let v=3;v*v<=L;v+=2)if(!sieve[v>>1])for(let j=v*v;j<=L;j+=2*v)sieve[j>>1]=1;
  p[0]=2;let ell=1;for(let v=3;v<=L&&ell<N;v+=2)if(!sieve[v>>1])p[ell++]=v;
  if(ell!==N)throw Error('short sieve');
  const x=Uint16Array.from(p.subarray(2),(v,i)=>(v-p[i+1])/2);
  const thresholds=[4,3,2], W=[0,0],D=[0,0,0],owners=[[],[],[]];
  function check(a,s,origin){
    const seam=s!==null;let n=a.length,m=0, t=0, work=0;
    const bad=thresholds.map(()=>-1);
    if(!seam)for(let i=0;i<n;i++)if(a[i]>m)m=a[i];
    for(;;){
      for(let k=0;k<3;k++)if(m>thresholds[k])bad[k]=t;
      if(n<=1||t===H||!seam&&m<=2)break;
      n--;t++;work+=n;m=0;
      if(!seam){for(let i=0;i<n;i++){const y=Math.abs(a[i+1]-a[i]);a[i]=y;if(y>m)m=y;}}
      else{for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);
           for(let i=Math.max(0,s-t);i<Math.min(n,s);i++)if(a[i]>m)m=a[i];}
    }
    W[+seam]+=work;
    for(let k=0;k<3;k++){const d=bad[k]+2;
      if(d>D[k]){D[k]=d;owners[k]=[];}if(d===D[k])owners[k].push([origin,seam?1:0]);
    }
  }
  for(let j=0;j<x.length;j+=B){
    check(x.slice(j,j+B),null,j);
    if(j)check(x.slice(j-H,Math.min(j+H,x.length)),H,j);
  }
  if(D[2]>H+1)throw Error('horizon insufficient');
  const d=D[2], w=Uint32Array.from(p.slice(1,d+2),(v,i)=>v-p[i]);
  for(let n=w.length;n>1;n--){
    if(w[0]!==1)throw Error('early wall');
    for(let i=0;i<n-1;i++)w[i]=Math.abs(w[i+1]-w[i]);
  }
  function apex(i){const a=x.slice(i,i+d);for(let n=a.length;n>1;n--)for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j+1]-a[j]);return a[0];}
  let n=x.length-d+1,zeros=0;
  while(zeros<n&&apex(zeros)===0)zeros++;
  if(zeros<n&&apex(zeros)!==1)throw Error('cap-four wall certificate fails');
  const dense=(d-1)*x.length-(d-1)*d/2;
  return {N,last:p[N-1],B,H,D,owners,W,dense,zeros,next:zeros===n?null:apex(zeros)};
}

const n=Number(process.argv[2]||10000000);
const bound=Number(process.argv[3]||180000000);
console.log(JSON.stringify(run(n,bound)));
