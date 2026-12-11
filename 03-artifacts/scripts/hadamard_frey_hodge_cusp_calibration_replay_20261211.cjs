const assert=require("node:assert/strict");
function agm(a,b){for(let i=0;i<100;i++){const p=(a+b)/2,q=Math.sqrt(a*b);if(Math.abs(p-q)<=3e-16*p)return p;a=p;b=q;}throw Error("agm");}
function mod(q){
 let s=0,u=0,v=q;
 for(let n=1;n<=32;n++){
  let d=0;for(let j=1;j<=n;j++)if(n%j===0)d+=j**3;
  s+=240*d*v;u-=24*Math.log1p(-v);v*=q;
 }
 return [Math.log1p(s),3*Math.log1p(s)+u];
}
function close(a,b,t=1e-10){assert(Math.abs(a-b)<=t*Math.max(1,Math.abs(a),Math.abs(b)));}
let count=0;
for(let t=4;t<=120;t++){
 for(const r of [1,3,5,17,31,65]){
  const b=2**t,a=r%4===3?r:-r,c=-(a+b);
  const M=Math.max(Math.abs(a),b,Math.abs(c)),m=Math.min(Math.abs(a),b,Math.abs(c));
  const s=m/M;
  const K=Math.PI/(2*agm(1,Math.sqrt(1-s))),Kc=Math.PI/(2*agm(1,Math.sqrt(s)));
  const L=2*Math.PI*Kc/K,q=Math.exp(-L);
  const [E,Jq]=mod(q),jh=L+Jq;
  const selected=Math.log(256)+3*Math.log1p(-s+s*s)-2*Math.log(s)-2*Math.log1p(-s);
  close(jh,selected);
  const Hodge=-.5*Math.log(16*K*Kc/M),hj=6*Math.log(M)+3*Math.log1p(-s+s*s);
  const R=3*E-6*Math.log1p(Jq/L);
  close(hj-12*Hodge,6*Math.log(2*Math.PI*jh)+R);
  assert(R>Math.exp(-jh)&&R<4000*Math.exp(-jh));
  count++;
 }
}
const rows=[];
for(const L of [20,50,100,250,500]){
 const q=Math.exp(-L),[E,Jq]=mod(q);
 rows.push([L,(3*E-6*Math.log1p(Jq/L))/q,720-4464/L]);
}
console.log({count,rows});
