// node replay.js
const assert=(b,m="assertion")=>{if(!b)throw Error(m)};
const mod=(x,p)=>(x%p+p)%p;
const p=19, H=[1,7,11], cosets=[];
for(let a=1,i=0;i<6;i++,a=2*a%19)cosets.push(H.map(h=>h*a%19));
assert(new Set(cosets.flat()).size===18&&2**3===8);
const allowed=[];
for(let a=0;a<64;a++)if([0,1,2].every(j=>((a>>j&1)+(a>>(j+3)&1))===1))allowed.push(a);
const rot=a=>(a<<1&63)+(a>>5),orbits=[];
const todo=new Set(allowed);
while(todo.size){const a=todo.values().next().value,A=new Set();for(let b=a;!A.has(b);b=rot(b)){A.add(b);todo.delete(b)}orbits.push(A.size);}
assert(orbits.sort((a,b)=>a-b).join()==="2,6");
const diff=[
 [1,4,5,6,7,9,11,16,17],
 [1,2,3,4,6,7,9,11,14],
 [1,2,3,4,5,6,7,8,9]
];
function dp(A){
 const adj=Array.from({length:p},(_,i)=>A.reduce((m,v)=>{const j=(i+v)%p;return j?m|1<<(j-1):m;},0));
 const n=p-1,Q=(1<<n)-1, f=new Float64Array((Q+1)*n);
 for(let bits=adj[0];bits;bits&=bits-1){const bit=bits&-bits,i=31-Math.clz32(bit);f[n*bit+i]=1;}
 for(let S=1;S<Q;S++)for(let b=S;b;b&=b-1){
   const i=31-Math.clz32(b&-b),v=f[n*S+i];if(!v)continue;
   for(let B=adj[i+1]&~S;B;B&=B-1){const bit=B&-B,j=31-Math.clz32(bit);f[n*(S|bit)+j]+=v;}
 }
 let h=0,c=0;
 for(let i=0;i<n;i++){const v=f[n*Q+i];h+=v;if(A.includes(p-1-i))c+=v;}
 return [h*p,c];
}
for(const [i,A] of diff.entries()){
 let profile=A.map(d=>A.filter(z=>A.includes(mod(z-d,p))).length);
 if(i===0)assert(profile.every(x=>x===4));
 if(i===1)assert(profile.sort((a,b)=>a-b).join()==="3,3,3,4,4,4,5,5,5");
 const [h,c]=dp(A);
 assert(h===[1172695746915,1167595581285,1184212824763][i]);
 console.log(A.join(","), h,c);
}

const lines=new Map();
function word(r,k){return (r[0]+3*r[1]+9*r[2])+" "+k;}
for(const I of [[0],[1],[2],[0,1],[0,2],[1,2],[0,1,2]]){
 for(let k=0;k<1<<(I.length-1);k++){
  const dir=I.map((_,i)=>i===0?1:(k>>(i-1)&1)?1:2);
  for(let j=0;j<3**I.length;j++){
   const q=I.map((_,i)=>Math.floor(j/3**i)%3);
   const pts=[0,1,2].map(r=>{
    const u=[0,0,0];for(let i=0;i<I.length;i++)u[I[i]]=1+mod(q[i]+r*dir[i],3);
    return u.join("");
   }).sort();
   lines.set(pts.join(","),I.length);
  }
 }
}
assert(lines.size===57);
const run=(f)=>[...lines].filter(([L])=>L===L.split(",").map(f).sort().join(","));
for(let i=0;i<27;i++){
 const t=[i%3,Math.floor(i/3)%3,Math.floor(i/9)];
 const h=t.filter(Boolean).length;
 const D=run(x=>[...x].map((z,i)=>z==="0"?"0":1+mod(Number(z)-1+t[i],3)).join(""));
 const e=[1,2,3].map(k=>D.filter(([,s])=>s===k).length).join(",");
 assert(e===["3,18,36","3,6,0","3,3,0","3,9,9"][h]);
}
const fixed=run(x=>x[2]+x[0]+x[1]).map(([L])=>L.split(",").map(x=>[...x].map(z=>Number(z)-1).join("")).join(",")).sort();
assert(fixed.join(";")==="000,111,222;012,120,201;021,102,210");
console.log("fixed branch masks",fixed,"remote six-cycles", (3250-10-10*54)/6);
