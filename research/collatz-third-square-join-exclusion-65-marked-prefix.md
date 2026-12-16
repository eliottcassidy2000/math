# Third fresh square join: exclusion through 65 steps

For the fixed two winning length-32 tapes, no smaller positive source makes a third fresh raw-square join through reverse length **65** on any rung k≥7 of the initial repeated 110 ascent. This extends the [64-step certificate](https://github.com/eliottcassidy2000/math/blob/dc4c1f93ba4e6c6f24072e63dd525c5dc323928b/research/collatz-third-square-join-exclusion-64.md). It neither rules out longer tapes nor treats other pairs or later landings.

The [marked ternary projection](https://github.com/eliottcassidy2000/math/blob/502ecadf9898e70d49e309b0a44ec72b943f0967/research/collatz-third-square-join-marked-prefix-congruence.md) already forces v²≡4 mod 9, equivalently B≡30838685117 mod 3²². Every higher ternary digit remains possible after projecting off the marked prime and dyadic phases. For each reverse-prefix state (j, ℓ, h), this gives one residue on c modulo 3^min(h,g+22), with g=2 floor(j/3)+(j mod 3). Once h reaches g+22, both reverse updates merely double the marked residue. At that point the prefix congruence cannot prune again, so the terminal linked prime checks remain essential.

The height and marked ternary checks leave 13,203,058 terminal tapes; 707,940 pass the dyadic test. All are eliminated. Full phase vetoes on the remaining tapes use primes no larger than 8,191.

## Replay

Use the [61-step census program](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), replace its `enumerate` and final driver as below, and keep the other functions unchanged. The full ternary phase code comes from the 63-step proof and is prefixed to avoid name conflicts.

```js
const enumerate=(L)=>{
const pow=(b,e)=>b**BigInt(e), p2=e=>p2s[e],p3=e=>p3s[e];
const R=2944409909n; const counts=[0,0],surv=[]; const p2s=Array.from({length:1200},(_,i)=>2n**BigInt(i)),p3s=Array.from({length:1200},(_,i)=>3n**BigInt(i));
const loc=(n,N,D)=>{if(!n)return true;let v=0;while(!(n%2n)){v++;n/=2n;} return v%2===0&&n*D%p2(Math.min(3,N-v))===1n;};
for(let q=1;pow(9n,q)*p2(L)<2n*pow(8n,q)*p3(L);q++)for(const r of [1,2]){
const j=3*q+r,k0=Math.max(7,q+1),B0=p2(3*k0),A=p3(2*q+r),dj=p2(j),d=r===1?7n:10n;
const g=2*q+r, top=Math.min(L,g+22), dt=p3(top), id=inv(dj,dt), P=14755320499n,J=p3(20),K=92064214136n; const b27=[4n].map(x=>mod((8n*J*x+K)*inv(P,dt),dt)); const tab=Array.from({length:L+1},()=>[]);
function dfs(l,h,c,w){
const a=A*p2(l),dh=p3(h),D=dj*dh,b=dj*c;
let T=tab[l][h]; if(!T){ const m=p3(Math.min(h,g+22)); const allowed=[...new Set(b27.map(B=>mod(-a*B*id,m)))];tab[l][h]=T=[m,allowed]; } const residue=mod(c,T[0]);if(!T[1].includes(residue))return;
if(a<D || a*B0+b<(B0-5n)*D){
counts[0]++;
const co=c-d*dh,ca=a+A*dh;let v=0, t0=co;
while(t0%2n===0n){v++;t0/=2n;}
for(let k=k0;k<=Math.max(k0,Math.floor((v+j+5)/3));k++){
const t=3*k-j,N=t+3,m=p2(N),z=((ca*p2(t)+co)%m+m)%m;
if(loc(z,N,dh)){counts[1]++;surv.push([j,l,h,c.toString(),w,k0,ca.toString(),co.toString()]);break;}
}}
if(l===L)return;
const n=L-l, aa=a*p2(n),bb=(b+D)*p2(n)-D*p3(n),dd=D*p3(n);
if(aa>=dd && aa*B0+bb>=(B0-5n)*dd)return;
dfs(l+1,h,2n*c,w+'0');dfs(l+1,h+1,2n*c-dh,w+'1');
}
dfs(1,0,-2n*d,'0');
}
return {counts,surv};};
```

```js
const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const v_P=14755320499n,v_J=3n**20n,v_K=92064214136n,v_R=2944409909n;
const v_E=[4920977179n,13043710528n,5666050279n,12298637428n];
const v_ES=[23573n,64920n,89109n,130456n];
const v_gcd=(a,b)=>b?v_gcd(b,a%b):a;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('v_inv');return v_mod(u,m);};
function v_classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=v_J*3n**g;if((ca*v_R+D*co)%dt)throw Error('census');
 const z=v_mod(-(ca*v_R+D*co)/dt*v_inv(ca/3n**g,Q),Q);
 const x=v_mod(((v_P*v_R-v_K)/v_J+v_P*z)*v_inv(8n,Q),Q);
 return [D*H*v_P,8n*v_J*ca,ca*v_K+D*co*v_P,v_ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}


function exactVeto(t, ceiling){
 const [F,A,B,phase]=v_classes(t);
 if(!phase.length)return "phase";
 const same=(a,m,b,n)=>(a-b)%v_gcd(m,n)===0n;
 for(const p of primes){if(p===3||p>ceiling)continue;const P=BigInt(p),sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const d=sq[6%p]?p-1:p+1,D=BigInt(d),g1=Number(v_gcd(D,v_P-1n)),g2=Number(v_gcd(D,131072n));
 const a=Number(v_mod(A*F,P)),b=Number(v_mod(B*F,P));let x=1,y=1,pass=false;
 for(let e=0;e<d;e++){const z=BigInt(e);if(sq[(a*y*y+b)%p]&&phase.some(([s,m])=>same(z,D,s,m)&&v_E.some(r=>same(s,m,r,v_P-1n)&&Number(r%BigInt(g1))===e%g1&&v_ES.some(t=>Number(t%BigInt(g2))===e%g2&&same(s,m,t,131072n)&&same(r,v_P-1n,t,131072n))))){pass=true;break;}[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}
 if(!pass)return String(p);
 }
 return "open";
}
const result=enumerate(65);
assert(result.counts.join()==="13203058,707940");
let full=0;
for(const t of result.surv){
  let z=check(t);
  if(z==="open")z=test3(t,3000)||"open";
  if(z==="open"){z=exactVeto(t,10002);full++;assert(z!=="open" && (z==="phase" || Number(z)<=8191));}
}
console.log({counts:result.counts,full});
```
