// Root-set enumeration adapted from Erdős's prime-field census (absolute-shtuka e3fad835); this adds the base-change maps and splitting profiles.
const add=(x,y)=>((x%5+y%5)%5)+5*((x/5|0)+(y/5|0))%25;
const neg=x=>((5-x%5)%5)+5*((5-(x/5|0))%5);
const sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{let a=x%5,b=x/5|0,c=y%5,d=y/5|0;return (a*c+2*b*d)%5+5*((a*d+b*c)%5);};
const inv=Array.from({length:25},(_,x)=>Array.from({length:25},(_,y)=>y).find(y=>mul(x,y)===1));
const det=(x,y)=>x===25?1:y===25?4:sub(x,y);
const key=S=>S.reduce((v,z)=>v+2**z,0);
function normalize(x,a,b,c){
 return x===a?25:x===b?0:x===c?1:mul(mul(det(x,b),det(c,a)),inv[mul(det(x,a),det(c,b))]);
}
function middle(S){
 let f=[1];for(let z of S)if(z!==25){let g=Array(f.length+1).fill(0);
 for(let i=0;i<f.length;i++){g[i]=sub(g[i],mul(z,f[i]));g[i+1]=add(g[i+1],f[i]);}f=g;}
 return f[4];
}
const P=[25,0,1,2,3,4], G=[];
for(const a of P)for(const b of P)if(a!==b)for(const c of P)if(a!==c&&b!==c)
 G.push(Array.from({length:26},(_,x)=>normalize(x,a,b,c)));
const F=Array.from({length:26},(_,x)=>x===25?25:sub(add(x%5,0),5*(x/5|0)));
const fStable=new Set(),gStable=new Map(),nGeoms=new Map();let kept=0;
for(let a=2;a<25;a++)for(let b=a+1;b<25;b++)for(let c=b+1;c<25;c++)
for(let d=c+1;d<25;d++)for(let e=d+1;e<25;e++){
 const S=[25,0,1,a,b,c,d,e]; if(!middle(S))continue;kept++;
 const k=key(S);if(!gStable.has(k)){
  const orbit=new Set();
  for(let x of S)for(let y of S)if(x!==y)for(let z of S)if(x!==z&&y!==z)
   orbit.add(key(S.map(w=>normalize(w,x,y,z))));
  const geo=Math.min(...orbit); for(const j of orbit)gStable.set(j,geo);
 }
 // Not used for rational-forms census; identifies which geometric orbits are Frobenius invariant.
 if(key(S.map(x=>F[x]))===k)fStable.add(k);
}


const code=p=>p.join("");
const perm=(p,q)=>q.map(i=>p[i]);
const canon=(p,A)=>A.map(g=>code(g.map((_,i)=>g[p[g.indexOf(i)]]))).sort()[0];
const order=p=>{let q=p,k=1;while(q.some((v,i)=>v!==i)){q=perm(p,q);k++;}return k;};
function power(p,b){let q=p.map((_,i)=>i);for(let i=0;i<b;i++)q=perm(q,p);return q;}
function maps(S,T){
 const out=[];
 for(const a of S)for(const b of S)if(a!==b)for(const c of S)if(c!==a&&c!==b){
  const D=S.map(x=>normalize(x,a,b,c));const W=T.map(x=>D.indexOf(normalize(x,T[0],T[1],T[2])));
  if(W.every(z=>z>=0))out.push(W);
 }
 return out;
}
const periods=[1,2,3,4,6,8,12,24], odd={},even={},from5={},from25={},merges={}, from5To25NoLift=0;
for(const b of periods){from5[b]=0;from25[b]=0;merges[b]={};}
let n=0,nStable=0,n5=0,n25=0;
for(const [k,v] of gStable)if(k===v){
 const S=Array.from({length:26},(_,i)=>i).filter(i=>k&(2**i));n++;
 const aut=maps(S,S),tw=maps(S,S.map(x=>F[x]));
 const reps=A=>[...new Map(A.map(p=>[canon(p,aut),p])).values()];
 const E=reps(aut),O=reps(tw); n25+=E.length;n5+=O.length;if(O.length)nStable++;
 for(const [C,H] of [[E,even],[O,odd]]) for(const p of C) H[order(p)]=(H[order(p)]??0)+1;
 for(const b of periods) {
  const counts=new Map();for(const p of O){const k=canon(power(p,b),aut);counts.set(k,(counts.get(k)??0)+1);}
  from5[b]+=counts.size;for(const n of counts.values())merges[b][n]=(merges[b][n]??0)+1;
  from25[b]+=new Set(E.map(p=>canon(power(p,b),aut))).size;
 }
}
if(n!==120||nStable!==20||n5!==34||n25!==184)throw Error("form count");
if(JSON.stringify(odd)!=='{"2":24,"4":7,"6":1,"8":2}'||JSON.stringify(even)!=='{"1":120,"2":59,"3":3,"4":2}')throw Error("splitting histogram");
if(JSON.stringify(periods.map(b=>from5[b]))!=="[34,25,33,22,24,21,21,20]")throw Error("prime-field image");
if(JSON.stringify(periods.map(b=>from25[b]))!=="[184,125,181,123,122,123,120,120]")throw Error("quadratic-field image");
console.log({n,nStable,n5,n25,odd,even,from5,from25,merges});
