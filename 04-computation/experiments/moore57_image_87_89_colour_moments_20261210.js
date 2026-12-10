// Exact finite replay for the Moore-57 image shell exclusions.
// Only small signed integers are used, all well below 2^53.
function reduce(WG) {

const W=+WG,s=W-56,E=58*W-3250;
const mod5=x=>(x%5+5)%5,C=x=>x*(x-1)/2;
const low=Math.ceil(W*(W-1)/E), out={};
function comp4(N,f){for(let b=0;b<=N;b++)for(let c=0;c<=N-b;c++)for(let d=0;d<=N-b-c;d++)f(N-b-c-d,b,c,d)}
const records=[];
for(let k=low;k<=s;k++)for(let inside=0;inside<=1;inside++){
 let r=s-k,u=57-k+inside,T=56+r, coeffs=[[],[]];
 for(let h=inside;h<=(inside?4:0);h++)comp4(k-inside,(a,b,c,d)=>{
 if(mod5(a+2*b+3*c+4*d-1-2*h))return;
 let sum=a+2*b+3*c+4*d+h, Q=a+4*b+9*c+16*d+h*h;
 (coeffs[0]).push([sum,Q,c+(h===3),d+(h===4)]);
 if(b+c+d===0)coeffs[1].push([sum,Q,c+(h===3),d+(h===4)]);
 });
 for(let b=0;b<=T;b++){
  let P=C(b);
  if(b*(u-1)>2*r*u || u*(b-r)-b>P || u*(2*b-r)>3*P+T+2*b)continue;
  if(b>0&&2*u-b-k>T-1)continue;
  if(56-s-b>=0&&58-s-b-k>=0)continue;
  let K=0,dom=Infinity, Ns=new Set(),other=false;
  for(let b2=0;b2<=b;b2++)for(let b3=0;b3<=b-b2;b3++){
    let b4=b-b2-b3,A=T-b;
    if(u*(2*b-r)>2*P+b2*b4+C(b3)+T+2*b)continue;
    for(let [M0,Q0,c0,d0] of coeffs[+(56-s-b>=0)]){
      let M=M0+A+2*b2+3*b3+4*b4,Q=Q0+A+4*b2+9*b3+16*b4;
      if(mod5(M))continue; const n3=c0+b3,n4=d0+b4,n2=M-W-2*n3-3*n4,L=116-W-k; if((n2||n4)&&(n2<L||n4<L))continue; if(n3&&n3-1<L)continue; 
      if(M*M-390*M+19500+50*Q+25*(c0+b3+2*(d0+b4))<0)continue;
      if(n2||n4){other=[k,n2,n3,n4,b2,b3,b4,M];continue;} K++;dom=Math.min(dom,b3);Ns.add(n3);
    }
  }
  if(K||other)records.push([k,inside,b,dom,K,[...Ns],other]);
 }
}
return records;

}
const C=x=>x*(x-1)/2;
let q=[-228,228,116,-46,-4,-53];
const V=(a,b)=>[1,a,b,C(a),C(b),a*b];
const dot=(x,y)=>x.reduce((s,z,i)=>s+z*y[i],0);
const f=(a,b)=>dot(V(a,b),q);
const types=(k,res)=>{
  let L=[];
  for(let a=0;a<=k;a++)for(let b=0;b<=k-a;b++)
    if((a+3*b-res)%5===0)L.push([a,b]);
  return L;
};
for(const W of [87,88,89,90]){
  const cap=W===90?11:9;
  if(W===90)q=[-33,33,1,-6,31,-8];
  if(types(cap,1).some(([a,b])=>f(a,b)<0))throw Error("exterior certificate fails");
  if(W===90&&6*(11*W-650)<=W*(W-10)/5)throw Error("ordinary 90 not excluded");
  const rows=new Map();
  let max=-Infinity;
  for(const [k,_inside,_b,_dom,_K,ns,other] of reduce(W)){
    if(other||k>cap)throw Error("unresolved broader colour pattern "+[W,k,other]);
    for(const n of ns){
      const m=W-n;
      const alpha=Math.min(...types(k-1,3).map(([a,b])=>2*f(a,b)+q[3]*a+q[5]*b));
      const beta=Math.min(...types(k-1,2).map(([a,b])=>2*f(a,b)+q[4]*b+q[5]*a));
      const upper=2*dot([3250,57*m,57*n,C(m),C(n),m*n],q)-m*alpha-n*beta;
      if(upper>=0)throw Error("nonnegative exterior sum not excluded "+[W,k,n,upper]);
      max=Math.max(max,upper);
      if(!rows.has(k))rows.set(k,new Set());
      rows.get(k).add(n);
    }
  }
  console.log(JSON.stringify({W,remaining:[...rows].map(([k,ns])=>[k,[...ns].sort((a,b)=>a-b)]),
    maximumDoubledUpperBound:max}));
}
