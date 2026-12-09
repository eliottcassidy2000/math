"use strict";
const ok=(v,s)=>{if(!v)throw Error(s)};
const comp=(f,g)=>g.map(x=>f[x]), key=a=>a.join("");
const gens=[0,1].map(x=>[0,1,2,3].map(i=>2*(x^((i>>1)|(i&1)))+(i>>1)));
const gs=[0,1].map(d=>gens[d].slice(0,3).map(x=>Math.min(x,2)));
function monoid(g){
 const id=g[0].map((_,i)=>i), s=[{w:"",a:id}], seen=new Set([key(id)]);
 for(const u of s)for(let b=0;b<2;b++){
  const a=comp(g[b],u.a);if(!seen.has(key(a))){seen.add(key(a));s.push({w:u.w+b,a});}
 }return s;
}
const s4=monoid(gens),s3=monoid(gs);ok(s4.length===41&&s3.length===24,"monoids");
const tr=(f,g)=>g.filter((x,i)=>f[x]===i).length;
const probes=s3.filter(o=>new Set(o.a).size>1);
const rows=probes.map(r=>r.a).concat([[0,0,0]]);
function distinguish(ps){return new Set(rows.map(f=>key(ps.map(x=>tr(f,x))))).size===22;}
let ct=0;
for(let i=0;i<21;i++)for(let j=i+1;j<21;j++)for(let k=j+1;k<21;k++){
 ok(!distinguish([probes[i].a,probes[j].a,probes[k].a]),"no three suffice");ct++;
}
function run(w,g){return [...w].reduce((a,b)=>comp(g[Number(b)],a),g[0].map((_,i)=>i));}
ok(distinguish(["111","0","1","01"].map(w=>run(w,gs))),"four traces");
const bucket={};
function pop(x){return x.toString(2).replace(/0/g,"").length;}
for(let m=1;m<16;m++){
 const bits=s=>s.map(x=>(m>>x)&1);
 const outs=s4.map(s=>bits(s.a));
 const h=x=>new Set(outs.map(s=>s[x]).join("")).size;
 const cell=new Set([0,1,2,3].map(x=>outs.map(s=>s[x]).join(""))).size;
 let k=cell+"";
 if(cell===4){
  const actual=outs.some(v=>new Set(v.map((e,i)=>""+e+outs[0][i])).size===4)?2:3;
  ok(actual===(pop(m)===2?2:3),"four-state cost");k+=":"+actual;
 }
 bucket[k]=(bucket[k]??0)+1;
}
ok(bucket["1"]===1&&bucket["3"]===6&&bucket["4:2"]===4&&bucket["4:3"]===4,"observer tiers");
ok(new Set(run("0",gens)).size===3&&new Set(run("0111",gens)).size===2&&key(run("0",gs))===key(run("0111",gs)),"same quotient different physical rank");
console.log({ports:s4.length,quotient:s3.length,periodicContextClasses:rows.length,failedTriples:ct,probeTiers:bucket});
