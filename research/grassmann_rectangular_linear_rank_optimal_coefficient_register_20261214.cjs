// F_3 checks for the smallest full and clipped 2x3 frame.
const p=3, pow=(a,b)=>a**b, mod=x=>(x%3+3)%3;
function spaces(n,k){
 const out=[];
 function piv(P,l){if(P.length===k){const U=Array.from({length:k},()=>Array(n).fill(0)),F=[];for(let i=0;i<k;i++){U[i][P[i]]=1;for(let j=P[i]+1;j<n;j++)if(!P.includes(j))F.push([i,j]);}
 for(let z=0;z<3**F.length;z++){let u=z;for(const [i,j] of F){U[i][j]=u%3;u=Math.floor(u/3);}out.push([P,U.map(r=>r.slice())]);}return;}for(let j=l;j<=n-(k-P.length);j++)piv([...P,j],j+1);}
 piv([],0);return out;
}
const elt=v=>v.map(mod);
function eltMul(a,b){const z=Array(5).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=x*y));for(let i=4;i>=3;i--){z[i-2]+=z[i];z[i-3]+=z[i];}return elt(z.slice(0,3));}
const t=[0,1,0], ONE=[1,0,0], ts=[ONE];for(let i=1;i<4;i++)ts.push(eltMul(ts.at(-1),t));
const coeff=Array.from({length:3},(_,h)=>Array.from({length:2},(_,i)=>Array.from({length:3},(_,j)=>ts[i+j][h])));
const full=Array.from({length:6},(_,h)=>Array.from({length:2},(_,i)=>Array.from({length:3},(_,j)=>+(h===3*i+j))));
const clip=Array.from({length:4},(_,h)=>Array.from({length:2},(_,i)=>Array.from({length:3},(_,j)=>+(h===i+j))));
const inside=(P,U,v)=>v.every((z,j)=>mod(z-U.reduce((s,r,i)=>s+v[P[i]]*r[j],0))===0);
const fixed=(W,bank)=>bank.every(C=>W[1].every(r=>inside(...W,[...C.map(a=>a.reduce((s,v,j)=>s+v*r[2+j],0)%3),0,0,0])));
const results=[];
for(const k of [2,3]){
 const V=spaces(5,k), f=V.filter(w=>fixed(w,full)).length, h=V.filter(w=>fixed(w,clip)).length, l=V.filter(w=>fixed(w,coeff)).length;
 if(f!==h||h!==l)throw Error("missed stabilizer");
 results.push({k,size:V.length,fixed:f,rank:2*(V.length-f)/3});
}
let impossible=0;
for(const [P,U] of spaces(4,3)){
 const singular=Array.from({length:26},(_,i)=>i+1).some(code=>{
  const s=U[0].map((_,j)=>mod(U.reduce((v,r,i)=>v+r[j]*Math.floor(code/3**i)%3,0)));
  return mod(s[0]*s[3]-s[1]*s[2])===0;
 });
 if(!singular)throw Error("unexpected full-rank subspace");
 impossible++;
}
console.log({impossible,results});