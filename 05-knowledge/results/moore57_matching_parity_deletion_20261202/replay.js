'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const pol=E=>E.reduce((s,i)=>s^(1n<<BigInt(i)),0n);
const pop=n=>{let r=0;for(;n;n&=n-1)r++;return r;};
function maker(n,adj){
 const r=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&adj(i,j)?1<<j:0).reduce((s,x)=>s|x,0));
 const m=new Map([[0,1n]]);
 return function M(S){
  function f(S){
   if(m.has(S))return m.get(S);
   const a=S&-S,v=31-Math.clz32(a),T=S^a;let p=f(T);
   for(let u=r[v]&T;u;u&=u-1)p^=f(T^(u&-u))<<1n;
   m.set(S,p);return p;
  }
  return f(S);
 };
}
function mul(a,b){let r=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)r^=a;return r;}
function pow(z,k){let v=1n;for(;k;k--)v=mul(v,z);return v;}
function fmul(a,b){let p=0;for(;b;b>>=1){if(b&1)p^=a;a<<=1;if(a&256)a^=0x11b;}return p;}
function fpow(a,b){let x=1;for(;b;b>>=1,a=fmul(a,a))if(b&1)x=fmul(x,a);return x;}
function feval(a,z){let r=0,x=1;for(;a;a>>=1n,x=fmul(x,z))if(a&1n)r^=x;return r;}
function det(A){
 for(let i=0;i<A.length;i++){
  let j=i;while(j<A.length&&!A[j][i])j++;
  if(j===A.length)return 0;
  [A[i],A[j]]=[A[j],A[i]];
  const inv=fpow(A[i][i],254);
  for(let k=i+1;k<A.length;k++)if(A[k][i]){
   const c=fmul(A[k][i],inv);
   for(let l=i+1;l<A.length;l++)A[k][l]^=fmul(c,A[i][l]);
  }
 }
 return A.reduce((s,r,i)=>fmul(s,r[i]),1);
}
const S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)S.push([i,j]);
const pa=(i,j)=>S[i].every(x=>!S[j].includes(x)), PM=maker(10,pa);
for(let s=0;s<1024;s++){
 const p=PM(s),q=PM(1023^s),m=3-pop(s)%2;
 for(let z=2;z<=12;z++){
  const u=z^1,w=fmul(z,fpow(u,254));
  ok(feval(q,z)===fmul(fpow(u,m),feval(p,w)),'all Petersen deletions');
 }
}
const hs=(i,j)=>{
 const b=Number(i>=25),c=Number(j>=25),x=i%5,y=j%5,s=Math.floor(i%25/5),t=Math.floor(j%25/5);
 if(b===c)return s===t&&[b?2:1,b?3:4].includes((y+5-x)%5);
 if(b)return hs(j,i);
 return (x+s*t)%5===y;
};
const labels=Array.from({length:50},(_,i)=>i);
const D=(xs,t)=>det(xs.map(i=>xs.map(j=>i===j?t:Number(hs(i,j)))));
for(const s of [[],[0],[0,1],[0,2],[0,1,2],[0,1,2,3,4],[0,1,2,3,4,25,26,27,28,29],[0,5,10,15,20,25,30,35,40,45]]){
 const R=labels.filter(i=>!s.includes(i));
 for(let t=2;t<54;t++){
  const u=t^1,tu=fmul(t,u),a=D(labels,t),b=D(s,u),c=s.length%2?fmul(fpow(t,2),fpow(u,253)):1;
  ok(fmul(D(R,t),fpow(tu,s.length))===fmul(fmul(a,b),c),'independent HS determinants');
 }
}
// All partial matchings between two C5s, excluding simultaneous adjacency.
const near=(i,j)=>[1,4].includes((i+5-j)%5),record=new Map();
function contacts(i,M,U){
 if(i===5){
   const e=M.length;
   let a=0,b=0;
   for(let j=0;j<e;j++)for(let k=j+1;k<e;k++){
    a+=Number(near(M[j][0],M[k][0]));b+=Number(near(M[j][1],M[k][1]));
   }
   const k=[e,...(e===2||e===3?[Math.min(a,b),Math.max(a,b)]:[])].join(',');
   const adj=(i,j)=>Math.floor(i/5)===Math.floor(j/5)?near(i%5,j%5):i<j?M.some(([x,y])=>x===i&&y===j-5):adj(j,i);
   const z=maker(10,adj)(1023);
   if(record.has(k))ok(record.get(k)===z,'same profile per contact type');else record.set(k,z);
   return;
 }
 contacts(i+1,M,U);
 for(let j=0;j<5;j++)if(!(U>>j&1)&&M.every(([a,b])=>!(near(a,i)&&near(b,j))))contacts(i+1,[...M,[i,j]],U|1<<j);
}
contacts(0,[],0);
const expected={'0':[0,2,4],'1':[0,1,2,3,4,5],'2,0,0':[0],'2,0,1':[0,3,4],'3,1,1':[0,1,5],'3,1,2':[0,1,3,5],'4':[0,2],'5':[0,1,2,3]};
ok(record.size===8&&new Set(record.values()).size===8,'distinct profiles');
for(const [k,a] of Object.entries(expected))ok(record.get(k)===pol(a),'pentagon polynomial');
ok(pow(3n,865).toString(2).replace(/0/g,'').length===32,'full coefficient count');
const N=3249,Q=[];
for(let q=1;q<=Math.floor(N/2);q++){
 const p=N-q;if(4*p*q>225*N)continue;
 for(let b=q%2;b<=q;b+=2)if(b>0&&(3025*q)%b===0){
  const D=3025*q/b;
  if(D>3247||(p*b)%q!==0||(3023*(p-q))%D!==0)continue;
  const c=p*b/q,z=3023*(p-q)/D,a=(D+z)/2,d=(D-z)/2;
  if(!Number.isInteger(a)||Math.abs(a)>p-1||Math.abs(d)>q-1||c>p)continue;
  if(a*a+b*c!==225+3023*p||d*d+c*b!==225+3023*q)continue;
  Q.push([q,a,b,c,d]);
 }
}
ok(JSON.stringify(Q)==='[[57,3079,55,3080,56]]','unique integral quotient');
ok(!Number.isInteger(Math.sqrt(225+3023*N)),'constant-sign case');
console.log('Matching transfer: all Petersen deletions, eight HS controls, eight pentagon signatures; unique missing-label quotient.');
