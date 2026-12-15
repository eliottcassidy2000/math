// Run: node eight-plane-node-contact.mjs instance.rec
// instance.rec is pinned at hodge-computer/sextics commit 83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0.
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';

function contact(raw,p,I){
const md=x=>(x%p+p)%p, inv=x=>{x=md(x);if(!x)throw Error("bad prime");for(let b=1;b<p;b++)if(md(b*x)===1)return b};
const a=inv(2),b=inv(2*I),power=(x,n)=>n?md(x*power(x,n-1)):1;
const choose=(n,k)=> k===0?1:choose(n-1,k-1)*n/k;
const m=raw.map(term=>{
 const [s,d="1"]=term.split("/"), ms=[...s.matchAll(/([XY])([012])(?:\*\*(\d+))?/g)];
 const n= +(s.match(/^\d+(?=\*)/)||["1"])[0]; const E=Array(6).fill(0);
 for(const t of ms) E[2*(+t[2])+(t[1]==="Y"?1:0)]=+(t[3]||1);
 return [md(n*inv(+d)),E];
});
return [0,1,2].map(i=>{
 const S=new Map(),j=(i+1)%3,k=(i+2)%3;
 for(const [c,E] of m){
   let P=[[c,[]]];
   for(let r=0;r<3;r++){
     const T=[],x=E[2*r],y=E[2*r+1];
     for(const [d,K] of P)for(let u=0;u<=x;u++)for(let v=0;v<=y;v++){
       const vdeg=u+v, udeg=x+y-vdeg;
       if(r===i ? 2*vdeg>4 : udeg+vdeg>4)continue;
       T.push([md(d*md(choose(x,u)*choose(y,v)*power(a,x)*power(b,y)*(v%2?-1:1))),K.concat(r===i?[0,vdeg]:[udeg,vdeg])]);
     }
     P=T;
   }
   for(const [d,K] of P){let w=2*K[2*i+1];for(let r=0;r<3;r++)if(r!==i)w+=K[2*r]+K[2*r+1];if(w<=4)S.set(K.join(""),md((S.get(K.join(""))||0)+d));}
 }
 const Q=r=>{let E=Array(6).fill(0);if(r!==i)E[2*r]=1;E[2*r+1]=1;return E};
 const at=E=>S.get(E.join(""))||0;
 const H=[0,1,2].map(r=>at(Q(r)));
 const cs=[2*j,2*j+1,2*k,2*k+1].map(v=>[0,1,2].map(r=>{const E=Q(r);E[v]++;return at(E)}));
 // When setting q_i=t_i q, u_j v_j=t_j q and u_k v_k=t_k q, each weight-three monomial
 // divisible by one of these quadrics has that divisor uniquely.
 const out=[];
 for(let s=1;s<p&&out.length<3;s++){
   const t=[1,s,md(-(H[0]+s*H[1])*inv(H[2]))];if(t[2]===0)continue;
   const l=cs.map(c=>md(c.reduce((z,u,v)=>z+u*t[v],0)));
   const q=md(t[j]*l[0]*l[1]-t[k]*l[2]*l[3]);
   if(q)out.push({t,l,q});
 }
 return {i,j,k,H,cs,out,terms:[...S],bad:[...S].filter(([key,d])=>d&&![0,1,2].some(r=>Q(r).every((e,v)=>+key[v]>=e)))};
});
}
function cubics(A){
const M=101,m=x=>(x%M+M)%M, inv=x=>{for(let y=1;y<M;y++)if(m(x*y)==1)return y;throw Error("bad")};
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]||0)+(b[i]||0)));
const sc=(a,c)=>a.map(x=>m(x*c));const mul=(a,b)=>a.reduce((z,x,i)=>add(z,Array(i).fill(0).concat(sc(b,x))),[]);
const at=(a,z)=>a.reduceRight((v,x)=>m(v*z+x),0);
return A.map(R=>{ const {i,j,k,H,cs}=R;const T=[[1],[0,1],[-H[0],-H[1]].map(x=>m(x*inv(H[2])))];const l=cs.map(c=>T.reduce((z,t,v)=>add(z,sc(t,c[v])),[]));const f=add(mul(T[j],mul(l[0],l[1])),sc(mul(T[k],mul(l[2],l[3])),-1));const [d,c,b,a]=f;const disc=m(b*b*c*c-4*a*c*c*c-4*b*b*b*d-27*a*a*d*d+18*a*b*c*d);const tr=m(-T[2][0]*inv(T[2][1]));const other=A.filter(r=>r!==R).map(B=> {const l=B.H.reduce((z,c,v)=>add(z,sc(T[v],c)),[]);const s=m(-l[0]*inv(l[1]));return {index:B.i,s,f:at(f,s)}});return {i,f,disc,tr,val0:d,valtr:at(f,tr),other};});
}
function a2(R,B){
const p=101,m=x=>(x%p+p)%p,I=x=>{for(let y=1;y<p;y++)if(m(y*x)==1)return y;throw Error("inv");};
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]||0)+(b[i]||0))), sc=(a,c)=>a.map(x=>m(x*c)), mul=(a,b)=>a.reduce((z,x,i)=>add(z,Array(i).fill(0).concat(sc(b,x))),[]), trim=a=>{while(a.length&&a.at(-1)==0)a.pop();return a}, rem=(a,b)=>{a=trim([...a]);while(a.length>=b.length){const q=m(a.at(-1)*I(b.at(-1))),d=a.length-b.length;for(let i=0;i<b.length;i++)a[i+d]=m(a[i+d]-q*b[i]);trim(a)}return a},gcd=(a,b)=>{a=trim([...a]);b=trim([...b]);while(b.length)[a,b]=[b,rem(a,b)];return trim(sc(a,I(a.at(-1))))};
return R.map(r=>{const {i,j,k,H,cs,terms}=r;
 const f=B[i].f,T=[[1],[0,1],[-H[0],-H[1]].map(x=>m(x*I(H[2])))],l=cs.map(c=>T.reduce((z,t,v)=>add(z,sc(t,c[v])),[]));
 const u=mul(T[j],l[1]),v=mul(T[j],l[0]),w=sc(mul(T[k],l[3]),-1),z=sc(mul(T[k],l[2]),-1), q=mul(T[j],mul(l[0],l[1]));
 const X=[];X[2*i]=[1];X[2*i+1]=mul(T[i],q);X[2*j]=u;X[2*j+1]=v;X[2*k]=w;X[2*k+1]=z;let F=[];
 for(const [key,c] of terms){const E=[...key].map(Number);if(E.reduce((s,e,i0)=>s+(i0===2*i+1?2:1)*e,0)!==4)continue;let h=[c];for(let v=0;v<6;v++)for(let e=0;e<E[v];e++)h=rem(mul(h,X[v]),f);F=rem(add(F,h),f)}
 return {i,q:rem(q,f),F,gq:gcd(q,f),gF:gcd(F,f)};
});}
const src=readFileSync(process.argv[2], 'utf8');
const raw=src.split('\nF: ')[1].split('\nA:')[0].replace(/\s+/g,'').split('+');
assert.equal(raw.length,236);
const A=contact(raw,101,10), C=cubics(A), B=a2(A,C);
for (const row of A) assert.deepEqual(row.bad,[]);
for (const row of C) {
 assert(row.f.length===4&&row.f[3]&&row.disc&&row.val0&&row.valtr);
 assert(row.other[0].s!==row.other[1].s);
 assert(row.other.every(x=>x.f));
}
for (const row of B){assert.deepEqual(row.gq,[1]);assert.deepEqual(row.gF,[1]);}
console.log(JSON.stringify({coefficients:A.map(({i,H,cs})=>({i,H,cs})),cubics:C,remainders:B},null,2));
