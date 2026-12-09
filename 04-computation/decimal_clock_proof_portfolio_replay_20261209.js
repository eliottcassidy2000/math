"use strict";
const assert=(x)=>{if(!x)throw Error("certificate failed")};
function clock(B,e,c){const b=BigInt(B), D=b-1n,M=D**BigInt(e), N=Number(D**BigInt(e-1));let r=BigInt(c);let a=[];for(let i=0;i<N;i++){a.push(Number(b*r/M));r=b*r%M}return a}
function cubic(x){let c=0;while(x){c+=(x%10)**3;x=Math.floor(x/10)}return c}
function longest(a){let N=a.length;if(N===1)return [0,0];let v=Array.from({length:N},(_,i)=>i),rk=Int32Array.from(a),p=1;for(;p<N;p*=2){ v.sort((i,j)=>rk[i]-rk[j]||rk[(i+p)%N]-rk[(j+p)%N]);let r2=new Int32Array(N), t=0, i0=v[0];for(let k=1;k<N;k++){let i=v[k];if(rk[i]!==rk[i0]||rk[(i+p)%N]!==rk[(i0+p)%N])t++;r2[i]=t;i0=i}rk=r2;if(t===N-1)break}if(p>=N)return [Infinity,0];let max=-1,at=0,j0=0;for(let k=1;k<N;k++){let i=v[k-1],j=v[k],l=0;while(l<N&&a[(i+l)%N]===a[(j+l)%N])l++;if(l>max){max=l;at=i;j0=j}}return [max+1,at,j0]}

function pte(s){
 let bin=[1];for(let i=0;i<s;i++)bin=[...bin,0].map((v,j)=>v-(bin[j-1]||0)); // (1-z)^s
 let bound=2**s,best=[...bin,...Array(9-s).fill(0)],Q=[],vis=0;
 function rec(i,plus,minus){
  vis++;
  if(i===10-s){let pp=plus,mm=minus;for(let j=i;j<10;j++){let p=0;for(let k=0;k<i;k++)p+=Q[k]*(bin[j-k]||0);pp+=Math.max(p,0);mm+=Math.max(-p,0);}
   if(pp+mm && pp+mm<bound){bound=pp+mm;best=Q.reduce((p,q,i)=>{bin.forEach((b,j)=>p[i+j]+=q*b);return p},Array(10).fill(0));}return}
  let fixed=0;for(let j=0;j<i;j++)fixed+=Q[j]*(bin[i-j]||0);
  let cap=(bound-2)/2;
  for(let p=(plus+minus===0?0:minus-cap);p<=cap-plus;p++){
    let pp=plus+Math.max(0,p), mm=minus+Math.max(0,-p);
    if(2*Math.max(pp,mm)>=bound)continue;
    Q[i]=p-fixed;rec(i+1,pp,mm);
  }Q.length=i;
 }
 rec(0,0,0);return {s,m:bound/2,p:best,vis};
}

assert(Array.from({length:9},(_,i)=>pte(i+1).m).join()==="1,2,3,4,7,12,28,70,256");
const a=clock(1000,2,1);
assert(a.every((v,i)=>v===(i===998?999:i)));
assert(longest(a.map(cubic)).join()==="11,100,10");
assert(longest(a.map(x=>+(x===0)))[0]===998);
function orbit(B,e){
 const b=BigInt(B),D=b-1n,M=D**BigInt(e);let r=1n,a=[];
 do {a.push(Number(b*r/M));r=b*r%M}while(r!==1n);return a;
}
for(const [B,e,N] of [[3,2,2],[3,3,2],[3,4,4],[7,3,18],[7,4,54],[7,5,324],[9,3,64],[10,4,729],[13,4,1728]])
 assert(orbit(B,e).length===N);
const b9=orbit(9,3);assert(Array.from({length:9},(_,d)=>b9.filter(x=>x===d).length).join()==="7,8,7,7,7,7,7,7,7");
const D=999n,n=15n;
function deficit(r,M){let min=M;for(let v=1n;v<n;v++){let z=v*r%M;let d=z<M-z?z:M-z;if(d<min)min=d}return M-n*min;}
let min=D*D;for(let j=0n;j<D;j++){let d=deficit(1n+j*D,D*D);if(d<min)min=d}
assert(min===8976n);
for(let e=2;e<=10;e++){
 const M=D**BigInt(e);let d=M,ports=[];
 for (let a=1n;a<n;a++) if(a%3n&&a%5n){
   const j=(a*M-n)/(n*D);
   for(const h of [j,j+1n]){let w=deficit(1n+h*D,M);if(w<d){d=w;ports=[a]}else if(w===d)ports.push(a)}
 }
 assert(d===(e%2?5964n:8976n)&&ports.length===1&&ports[0]===(e%2?8n:1n));
}
function countWindow(B,e,A){
 const b=BigInt(B),D=b-1n,N=D**BigInt(e-1),M=D*N;let r=1n,c=Array(Number(A)).fill(0);
 for(let j=0n;j<N;j++){c[Number(A*r/M)]++;r=b*r%M}
 const ceil=(a,b)=>(a<0n?a/b:(a+b-1n)/b);
 for(let v=0n;v<A;v++)assert(BigInt(c[Number(v)])===ceil((v+1n)*M-A,A*D)-ceil(v*M-A,A*D));
}
for(const [B,e,A] of [[9,3,81n],[10,3,100n],[10,4,1000n],[1000,2,1000n]])countWindow(B,e,A);
const intervals=[[1,[[67,2000],[933,14000]]],[2,[[6067,13000],[1933,4000]]],[3,[[4067,13000],[1933,6000]]],[4,[[2067,8000],[2933,11000]]],[5,[[2067,11000],[1933,10000]]],[6,[[2067,12000],[1933,11000]]],[7,[[1067,8000],[1933,14000]]],[8,[[1067,9000],[933,7000]]],[9,[[3067,7000],[4933,11000]]],[10,[[2067,7000],[3933,13000]]],[11,[[1067,4000],[1933,7000]]],[12,[[2067,5000],[2933,7000]]],[13,[[5067,11000],[933,2000]]],[14,[[67,1000],[933,13000]]]];
const good=([a,b],vs)=>vs.every(v=>{const r=(a*v)%b;return 1000*Math.min(r,b-r)>67*b});
const cmp=([a,b],[c,d])=>a*d-c*b;
const speeds=Array.from({length:14},(_,i)=>i+1);
for(const [omit,[l,r]] of intervals){
 const vs=speeds.filter(v=>v!==omit);
 assert(50000*(r[0]*l[1]-l[0]*r[1])>134*r[1]*l[1]);
 const cuts=[l,r];
 for(const v of vs)for(let j=0;j<=v;j++)for(const s of [-67,67]){
   const p=[1000*j+s,1000*v];if(cmp(l,p)<0&&cmp(p,r)<0)cuts.push(p);
 }
 cuts.sort(cmp);
 const a=cuts.filter((p,i)=>!i||cmp(p,cuts[i-1]));
 assert(a.slice(1,-1).every(p=>good(p,vs)));
 for(let i=1;i<a.length;i++)assert(good([a[i][0]+a[i-1][0],a[i][1]+a[i-1][1]],vs));
 for(let v=15;v<=49;v++)assert(Array.from({length:999},(_,h)=>h).some(h=>good([1+999*h,998001],[...vs,v])));
}
{


function widest(vs) {
 let a=[[0,1],[1,2]];
 for(let w of vs)for(let j=0;j<=w/2;j++)for(let c of [-67,67]){let p=1000*j+c,q=1000*w;if(p>=0&&2*p<=q)a.push([p,q]);}
 a.sort(cmp);a=a.filter((x,i)=>!i||cmp(x,a[i-1]));
 let runs=[];
 for(let i=1;i<a.length;i++){const [p,q]=a[i-1],[r,t]=a[i];if(good([p+r,q+t],vs)){if(runs.length&&cmp(runs.at(-1)[1],a[i-1])===0&&good(a[i-1],vs))runs.at(-1)[1]=a[i];else runs.push([a[i-1],a[i]])}}
 let best=[0,1];for(const [[p,q],[r,t]] of runs){let z=[r*q-p*t,q*t];if(cmp(best,z)<0)best=z;}return best;
}
const sp=Array.from({length:14},(_,i)=>i+1), cores=[];
let min=[1,1],who=null;
for(let i=1;i<=14;i++)for(let j=i+1;j<=14;j++){
 let vs=sp.filter(v=>v!==i&&v!==j);cores.push([i,j,vs]);let w=widest(vs);if(cmp(w,min)<0){min=w;who=[i,j];}
}
const cutoff=Math.floor((2*134*866*min[1])/(732000*min[0]))+1;
let min2=[1,1],who2=null;
for(const [i,j,vs] of cores)for(let x=15;x<cutoff;x++){let w=widest([...vs,x]);if(cmp(w,min2)<0){min2=w;who2=[i,j,x];}}
const cap=Math.floor(134*min2[1]/(1000*min2[0]))+1;

assert(cutoff===68&&cap===67);
assert(cmp(min,[526000,112000000])===0&&cmp(min2,[1377000,684000000])===0);

let mask=[0n];for(let v=1;v<68;v++){let z=0n;for(let h=0;h<999;h++)if(good([1+999*h,998001],[v]))z|=1n<<BigInt(h);mask.push(z);}
const misses=[];let total=0;
for(const [i,j,vs] of cores){let A=vs.reduce((z,v)=>z&mask[v],(1n<<999n)-1n);
 for(let x=15;x<68;x++)for(let y=x+1;y<68;y++){total++;if(!(A&mask[x]&mask[y]))misses.push([i,j,x,y]);}}
assert(total===125398&&misses.length===0);
}
console.log("All decimal clock portfolio certificates passed.");
