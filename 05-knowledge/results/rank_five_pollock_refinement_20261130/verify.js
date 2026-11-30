const assert=require("node:assert/strict");
const F=x=>(x*x*x-x)/6;
const prod=a=>a.reduce((a,b)=>a*b,1);
const sum=a=>a.reduce((a,b)=>a+b,0);
function det(m) {
  if (!m.length) return 1n;
  return m[0].reduce((z,x,j)=>z+(j%2?-1n:1n)*BigInt(x)*
    det(m.slice(1).map(row=>row.filter((_,k)=>k!==j))),0n);
}
const gram=(d,w,k=1)=>d.map((x,i)=>d.map((_,j)=>(i===j?x:0)+k*w[i]*w[j]));
function sqrt(x) {
  if(x<0) return -1;
  const y=Math.round(Math.sqrt(x));
  return y*y===x?y:-1;
}
for(const r of [2,4,12,22]) for(const s of [1,2,3,4,5,7]) for(const t of [1,3,7,11]){
 const M=r+2*s+t+2,b=[r,s,t,s,1],w=[r/2,t,s];
 assert.equal(det(gram(b,b)),BigInt(M*r*s*s*t));
 assert.equal(det(gram([r,4*t,2*s],w,2)),BigInt(4*M*r*s*t));
}
const b=[12,4,3,4,1,1];
for(const [i,d] of [[1,3024],[2,4224]]) {
 const k=b.filter((_,j)=>j!==i).slice(0,-1);
 assert.equal(det(gram(k,k)),BigInt(d));
}
for(let m=1;m<=100;m+=2) {
 const t=5*m*m-2;
 assert.equal((40*m*t)/120,F(2*m)+2*F(m));
}
function select(m) {
 const out=[];
 for(let e=1;e<=Math.floor(m/4);e++) {
  const P=2*m*e*e,S=2*(m-e);
  for(let A=1;A*A*A<=P;A++){
   if(P%A) continue;
   const R=S-A, D=sqrt(R*R-4*(P/A));
   if(D<0 || (R-D)%2) continue;
   const B=(R-D)/2,C=(R+D)/2;
   if(B<A || C>=A+B) continue;
   out.push([(A+B-C)/2,(A+C-B)/2,(B+C-A)/2,m+e]);
  }
 }
 return out.sort((a,b)=>a.join(",").localeCompare(b.join(",")));
}
function brute(m){
 const out=[];
 for(let a=1;4*a<=2*m;a++) for(let b=a;a+3*b<=2*m;b++)
  for(let c=b;a+b+2*c<=2*m;c++){
   const d=2*m-a-b-c;
   if(sum([a,b,c,d].map(F))===2*F(m)) out.push([a,b,c,d]);
  }
 return out.sort((a,b)=>a.join(",").localeCompare(b.join(",")));
}
for(let m=1;m<=128;m++) assert.deepEqual(select(m),brute(m));
for(const [m,a] of [[21,[1,6,9,26]],[33,[3,9,13,41]]]) assert.ok(select(m).some(v=>String(v)===String(a)));
for(let v=2;v<=12;v++) for(let k=1;k<=9;k++){
 const m=k*v*v,x=k,d=k*v;
 const a=[x,x,m-x-d,m-x+d];
 assert.ok(a.every(x=>x>0));
 assert.equal(sum(a),2*m);assert.equal(sum(a.map(F)),2*F(m));
 assert.ok(sum(a.map(x=>x*x))<2*m*m);
 assert.ok(select(m).some(v=>String(v)===String(a.sort((x,y)=>x-y))));
}
console.log("All exact checks passed.");
