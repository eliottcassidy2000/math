
const eq=(a,b,e=1e-11)=>Math.abs(a-b)<e;
const prod=(a,b)=>a.map((r,i)=>b[0].map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0)));
const F=a=>[[a,-1],[1,0]],G=[[0,1],[-1,0]];
const U=a=>prod(F(a),G);
let algebra=0,triangles=0,dotchecks=0;
const compare=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
for(let a=-20;a<=20;a++)for(let b=-20;b<=20;b++){
 if(!compare(prod(U(a),U(b)),U(a+b)))throw Error("addition");
 if(!compare(prod(F(a),F(b)),[[a*b-1,-a],[b,-1]]))throw Error("product");
 algebra+=2;
}
const v=[1,-1].flatMap(s=>[1,-1].map(t=>[s,t,s*t].map(x=>x/Math.sqrt(3))));
const dot=(u,v)=>u.reduce((z,x,i)=>z+x*v[i],0);
let E=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 const x=dot(v[i],v[j]),r=v[i].map((a,k)=>-(3*a+2*v[j][k])/3);
 if(!eq(x,-1/3)||!eq(dot(r,r),1))throw Error("anchor");
 E+=2*x+3*dot(v[i],r)+2*dot(v[j],r);triangles++;
}
if(!eq((42-E)/2,32)||!eq((84-2*E)/2,64))throw Error("cut");
for(let j=-15;j<=15;j++)for(let k=0;k<=30;k++){
 const c=j/16,x=k/15-1,s=(1+Math.max(0,c))/2,b=2*(s-c)/(1-s*s),h=1+s*b,w=b/h;
 const t=Math.sqrt(1+b*b+2*b*x);
 if(!eq(w*(x-c)-t+h,(t-h)**2/(2*h)))throw Error("pair square");
 dotchecks++;
}
console.log(JSON.stringify({algebra,triangles,dotchecks}));
