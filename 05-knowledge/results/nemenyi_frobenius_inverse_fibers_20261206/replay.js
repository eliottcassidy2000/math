'use strict';
const ok=(v,s)=>{if(!v)throw Error(s)};
const m=x=>((x%3)+3)%3;
const D=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const I=v=>m(v[0])+3*m(v[1])+9*m(v[2]);
const add=(a,b)=>I(D(a).map((x,i)=>x+D(b)[i]));
const mul=(a,b)=>{
 const c=Array(5).fill(0);
 D(a).forEach((x,i)=>D(b).forEach((y,j)=>c[i+j]+=x*y));
 for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}
 return I(c);
};
const neg=a=>I(D(a).map(x=>-x));
const pow=(a,n)=>n?mul(a,pow(a,n-1)):1;
const F=Array.from({length:27},(_,x)=>x);
function count(a,b){
 const pts=[null];
 for(const x of F)for(const y of F)
  if(pow(y,2)===add(add(add(pow(x,3),neg(pow(x,2))),mul(a,x)),b))pts.push([x,y]);
 const fixed=pts.filter(P=>P===null||P.every(x=>pow(x,3)===x));
 ok(pts.length===20&&fixed.length===5,'elliptic clock');
 ok(pts.filter(P=>P===null||P[1]===0).length===4,'two torsion');
}
count(0,1);count(2,2);
const cyc=[0,2,3,1];
const states=Array.from({length:20},(_,i)=>i);
const pi=i=>4*Math.floor(i/4)+cyc[i%4];
function cycles(p){const seen=new Set(),cs=[];for(let i=0;i<p.length;i++)if(!seen.has(i)){let j=i,n=0; do{seen.add(j);j=p[j];n++}while(j!==i);cs.push(n)}return cs.sort().join('')}
ok(cycles(states.map(pi))==='1111133333','state orbits');
const C=Array.from({length:60},(_,x)=>x);
const step=(v,k)=>k===0?v:k===1?cyc[v]:cyc[cyc[v]];
const A=C.map(g=>states.map(x=>4*((Math.floor(g/12)+Math.floor(x/4))%5)+(Math.floor(g%12/3)^step(x%4,g%3))));
ok(new Set(A.map(p=>p.join())).size===60&&new Set(A.map(p=>p[0])).size===20,'minimal transitive group');
function perms(a){return a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));}
const S4=perms([0,1,2,3]);
const clock=S4.map(s=>S4.findIndex(t=>t.join()===s.map(x=>cyc[x]).join()));
ok(cycles(clock)==='33333333','permutohedron lift');
ok(S4.filter(s=>s[0]===0).length===6&&S4.every((s,i)=>S4[clock[i]][0]===cyc[s[0]]),'frame projection');
for(let f=0;f<27;f++)for(let g=0;g<27;g++){
 const sf=D(f).reduce((a,b)=>a+b,0),sg=D(g).reduce((a,b)=>a+b,0);
 for(let i=0;i<3;i++)ok(m(D(f)[(i+1)%3]-2*D(f)[i]+D(f)[(i+2)%3])===m(sf),'Laplacian');
}
console.log('Both finite-field curves, Frobenius lift, four-site frame quotient, and characteristic-3 Laplacian checked.');
