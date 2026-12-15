const assert=require('node:assert/strict');
const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0);
const abs=(x,y)=>assert(Math.abs(x-y)<1e-9,[x,y]);
const X=[1,0,0],Y=[0,1,0],Z=[0,0,1],neg=z=>z.map(x=>-x);
const V=(y,z)=>y.map((x,i)=>(3*x+4*z[i])/5);
const gate={
  0:[15,20,12,25,36],
  '0.6':[153,170,90,289,324],
  '0.8':[703,740,380,1369,1444]
};
for(const [target,[a,b,w,h]] of Object.entries(gate)){
 const c=+target;
 abs(h*h,a*a+b*b+2*a*b*c);abs(w,a*b/h);
}
abs(153**2*170**2/(289*(153+170+289)**2),25/4);
abs(703**2*740**2/(1369*(703+740+1369)**2),25);
abs((6/5)**2/(4+2/(25/4))+(8/5)**2/(4+2/25),49/51);
const A=[['x','y',0],['x','z',0],['y','z',0]];
const B=[['x','y',0],['x','zB',0],['y','zB',0],['x','v',0],['y','v',.6],['zB','v',.8]];
const C=[['x','yC',0],['x','z',0],['yC','z',0],['x','v',0],['yC','v',.6],['z','v',.8]];
const q=(charts,VV)=>{for(const [i,j,c] of charts)abs(dot(VV[i],VV[j]),c);};
q([...A,...B],{x:X,y:Y,z:Z,zB:neg(Z),v:V(Y,neg(Z))});
q([...A,...C],{x:X,y:Y,z:Z,yC:neg(Y),v:V(neg(Y),Z)});
q([...B,...C],{x:X,y:Y,z:Z,yC:Y,zB:Z,v:V(Y,Z)});
const unique=[...new Map([...A,...B,...C].map(x=>[x.slice(0,2).sort().join(','),x])).values()];
assert.equal(unique.length,12);
assert.equal(unique.reduce((s,[,,c])=>s+gate[c][4],2),3826);
console.log({anchors:6,probes:unique.length,sumOfLocalMaxima:3826,gap:'49/51'});
