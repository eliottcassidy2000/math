"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
let boards=0, profiles=0;
function run(p,which){
 const n=p.length,Q=4*p.reduce((a,b)=>a*b,1),T=p.map((_,i)=>which.includes(i));
 const parts=[p.map((_,i)=>i).filter(i=>!T[i]),p.map((_,i)=>i).filter(i=>T[i])];
 const edge=(i,j)=>[ (p[i]-2)*(p[j]-2),4*p[i]*p[j] ];
 const blockEdges=a=>a.length<=1?[]:(a.length===2?[[a[0],a[1]]]:
  [[a.at(-2),a.at(-1)],...a.slice(2).map((_,i)=>[a[i],a[i+2]])]);
 const gaps=a=>[[p[a[0]]-2,2*p[a[0]]],...a.slice(1).map((j,i)=>[p[j]-p[a[i]],p[j]*p[a[i]]])];
 const Qprod=([a,b],[c,d])=>Q/(b*d)*(a*c);
 const D=Math.min(...parts.flatMap(a=>{
  const g=gaps(a);return g.slice(2).map((v,i)=>Qprod(g[i],v));}));
 const L=parts.map(a=>a.length===1?Infinity:Qprod(edge(a[0],a[Math.min(a.length-1,2)]),[1,1]));
 const S=2*Math.min(...L);
 const U=Math.min(...parts.flatMap(a=>a.map(i=>p[i]===3||a.length===1?Infinity:
   blockEdges(a).filter(e=>e.includes(i)).reduce((sum,e)=>{
    const x=p[e[0]===i?e[1]:e[0]];return sum+Q/(2*p[i]*x)*(x-2);},0))));
 const g=parts[0],G=g.length===1?Q/(2*p[g[0]]):Q/(p[g.at(-1)]*p[g.at(-2)]);
 const expected=Math.min(D,L[0]+L[1],S,U,G);
 const options=p.map((pi,i)=>{
  const o=[];for(let a=1;a<pi;a++)for(let b=1;b<=pi-a;b++)
  if(a+b===pi||(!T[i]&&a+b===pi-1&&Math.min(a,b)===1))o.push([a,b]);
  return o;
 });
 let best=-1,second=-1;
 function save(v){if(v>best){second=best;best=v;}else if(v<best&&v>second)second=v;}
 function walk(ord,rem){
  if(rem.length){rem.forEach(v=>walk([...ord,v],rem.filter(x=>x!==v)));return;}
  const V=[];
  function visit(k,extra){
   if(k<n){for(const a of options[ord[k]]){
    const more=a[0]+a[1]!==p[ord[k]];if(extra&&more)continue;V.push(a);visit(k+1,extra||more);V.pop();
   }return;}
   const s=[];
   for(let h=0;h<n;h++){
    const k=(h+1)%n,i=ord[h],j=ord[k],F=V[h],G=V[k];
    const c0=F[0]*G[T[j]&&k===0?0:1];
    const c1=F[T[i]?1:0]*G[T[j]&&k!==0?0:1];
    s.push((c0+c1)*Q/(2*p[i]*p[j]));
   }
   const v=s.reduce((a,b)=>a+b,0);
   save(v);s.forEach(x=>save(v-x));profiles++;
  }visit(0,false);
 }
 walk([0],p.slice(1).map((_,i)=>i+1));
 assert(best-second===expected,"mixed exact second endpoint score");
 boards++;
}
run([3,5,7,11],[0,2]);
run([3,5,7,11],[0]);
run([3,5,7,11],[1,2,3]);
run([3,5,7,11,13],[0,2,4]);
run([3,5,7,11,13],[0,2]);
console.log(JSON.stringify({boards,profiles}));
