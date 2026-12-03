'use strict';

const file=require('node:fs').readFileSync(process.argv[2],'utf8');
const raw=file.split("PRIMGRP[56]:=[")[1].split("\n];")[0];
const parse=line=>line.slice(line.indexOf("[(")+1,line.lastIndexOf(")]")+1).split("),(").map((g,i,L)=>{
 if(i>0)g="("+g;if(i<L.length-1)g+=")";
 const p=Array.from({length:56},(_,i)=>i);
 for(const c of [...g.matchAll(/\(([0-9,]+)\)/g)]){const a=c[1].split(",").map(x=>+x-1);a.forEach((v,i)=>p[v]=a[(i+1)%a.length]);}
 return p;
});
const lines=raw.split("\n").filter(x=>x.startsWith("["));
const gens=lines.filter(x=>/^\[\d/.test(x)).map(parse);
if(lines.length!==9||gens.length!==5||!lines.slice(5).every((line,i)=>line.startsWith(['["sets",["Alt",8],3]','["sets",["Sym",8],3]','["Alt"]','["Sym"]'][i])))throw Error("unexpected library block");

const q=56, id=Array.from({length:q},(_,i)=>i);
function close(gens){
 const group=[id], known=new Set([String.fromCharCode(...id)]);
 for(let i=0;i<group.length;i++)for(const p of gens){const x=group[i].map(j=>p[j]),k=String.fromCharCode(...x);if(!known.has(k)){known.add(k);group.push(x);}}
 return group;
}
const bit=Array.from({length:q*q},(_,i)=>1n<<BigInt(i));
const pos=new Map(bit.map((x,i)=>[x,i]));
const bin=(p)=>p.reduce((r,v,i)=>r|bit[i*q+v],0n);
let gid=0;
for(const gen of gens){
const group=close(gen);
const G0=group.filter(p=>p[0]===0);
const orb=new Set(id);const subs=[];for(const x of orb){const u=[...new Set(G0.map(p=>p[x]))];subs.push(u);for(const y of u)orb.delete(y);}
const orbit=subs.find(o=>o.length===10);
const set=new Set(orbit), rows=Array.from({length:q},()=>null);for(const p of group)if(!rows[p[0]])rows[p[0]]=new Set(orbit.map(i=>p[i]));
let freqs={};for(let i=1;i<q;i++){const k=+set.has(i)+":"+[...rows[i]].filter(j=>set.has(j)).length;freqs[k]=(freqs[k]??0)+1}
const d=group.filter(p=>!p.some((x,i)=>x===i));
const basis=[];
function reduce(v,extend){
 while(v){const i=pos.get(v&-v);if(basis[i]!==undefined)v^=basis[i];else {if(extend)basis[i]=v;return v;}}
 return 0n;
}
for(const p of d)reduce(bin(p),true);
const feasible=reduce(((1n<<BigInt(q*q))-1n)^bin(id),false)===0n;
if (rows.some((r,i)=>r.has(i)||[...r].some(j=>!rows[j].has(i))))throw Error("orbital graph must be simple symmetric");
if(JSON.stringify(freqs)!==JSON.stringify({"0:2":45,"1:0":10})||basis.filter(x=>x!==undefined).length!==[1278,1408,1442,1568,1570][gid++]||!feasible)throw Error("unexpected audit");
console.log({order:group.length,subs:subs.map(x=>x.length),freqs,derangements:d.length,binaryRank:basis.filter(x=>x!==undefined).length,feasible});
}
