'use strict';
const ok=(v,m)=>{if(!v)throw Error(m);};
const F=new Int32Array(1<<20);
for(let u=1;u<F.length;u++)F[u]=F[u>>1]+(u&1?0:(u>>1)+(u>>1&1));
const P0=u=>15+9*F[u]+27*u+9*(u&1);
const bits=u=>[...u.toString(2)].map(Number);
function protectedWord(u){const s=u.toString(2);return s.length>=6&&s.startsWith('10010');}
function padded(u,flip){
 const b=bits(u),t=b.length,a=t+6,N=a+1;
 const core=flip?[8,33,59,50,35,1]:[10,32,59,50,35,1];
 const r=Array(N).fill(0);
 for(let i=0;i<t;i++){
  for(let j=i+1;j<a;j++)r[i]|=1<<j;
  if(b[i])r[a]|=1<<i;else r[i]|=1<<a;
 }
 for(let i=0;i<6;i++){r[t+i]=core[i]<<t;if(51>>i&1)r[a]|=1<<(t+i);else r[t+i]|=1<<a;}
 return r;
}
function count(r,cycle){
 const N=r.length,M=1<<N,a=N-1,d=new Float64Array(M*N);
 if(cycle)d[(1<<a)*N+a]=1;else for(let i=0;i<N;i++)d[(1<<i)*N+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<N;i++)if(d[s*N+i]){
  for(let b=r[i]&~s;b;b&=b-1){const j=31-Math.clz32(b&-b);d[(s|(1<<j))*N+j]+=d[s*N+i];}
 }
 let x=0;for(let i=0;i<N;i++)if(!cycle||(r[i]>>a&1))x+=d[(M-1)*N+i];
 return x;
}
for(const u of [36,37,72,75,145,578]){
 const t=bits(u).length, a=(1<<(t-2))|(1<<(t-5)),b=(1<<(t-3))|(1<<(t-4));
 const h=P0(u),g=P0(u^a)-h,j=P0(u^b)-h;
 ok(g>0&&j>0,'positive protected gains');
 for(let i=0;i<2;i++)for(let s=0;s<2;s++)for(let k=0;k<2;k++){
   const r=padded(u^(i?a:0)^(s?b:0),k);
   ok(count(r,false)===h+i*g+s*j+2*k&&count(r,true)===1,'independent DP');
 }
 if(u===37)ok(h===1149&&g===396&&j===144,'example');
}
function inverse(h){
 const J=(h-15)/9; if(J<0||!Number.isInteger(J))return [];
 let B=2,L=1;while(B*B<J){B*=2;L++;}
 const out=[];
 for(let b=0;b<B;b++){
  let r=0;for(let j=0;j<L;j++)r=2*r+(b>>j&1);
  const c=Number(b<B/2),a=4*B-1-r,Y=J-F[b]-3*b-(b&1);
  if(Y<0)continue;
  const p=Math.floor(Y/a),u=p*B+b;
  if(a*p+F[p]+c*(p&1)===Y&&protectedWord(u))out.push(u);
 }
 return out;
}
let source=0,seen=new Set();
for(let u=1;u<F.length;u++)if(protectedWord(u)){source++;const h=P0(u);seen.add(h);if(u<4096)ok(inverse(h).includes(u),'inverse');}
ok(source===65534&&seen.size===62366,'height census');
for(let j=1;j<=6;j++){const u=18*4**j,k=9*2**j-1;ok(P0(u)===648*4**j-21&&P0(u)>8*k*k+14*k+3,'old inverse excludes');}
{
 const u=74,t=bits(u).length,a=(1<<(t-2))|(1<<(t-5)),b=(1<<(t-3))|(1<<(t-4));
 const h=P0(u),g=P0(u^a)-h,j=P0(u^b)-h;
 ok(h===2481&&g===1044&&j===288&&h%4===1&&g%4===0&&j%4===0,'signed fork data');
}
console.log('Six full cubes, exact inverse, exclusions and finite height census passed.');

{
const N=6,M=64,all=63,arcs=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)arcs.push([i,j]);
const P=1<<15, bits=Array.from({length:M},(_,s)=>Array.from({length:N},(_,i)=>i).filter(i=>s>>i&1));
const records=Array.from({length:6},()=>[]);
const d=new Int16Array(M*N),st=new Int16Array(M*N),h=new Int16Array(M),r=new Int16Array(N),tab=Array.from({length:6},()=>new Int16Array(5*P));
for(let m=0;m<P;m++){
 r.fill(0);for(let i=0;i<15;i++){const [u,v]=arcs[i];if(m>>i&1)r[u]|=1<<v;else r[v]|=1<<u;}
 h[0]=1;
 for(let s=1;s<M;s++){let t=0;for(const i of bits[s]){
  const z=s^(1<<i);let a=0,b=0;if(!z)a=b=1;else for(const j of bits[z]){if(r[j]>>i&1)a+=d[z*N+j];else b+=st[z*N+j];}
  d[s*N+i]=a;st[s*N+i]=b;t+=a;
 }h[s]=t;}
 for(let l=1;l<=5;l++){
  const a=(1<<l)-1, k=m*5;let c=0,j=0,o=0,h0=0,c0=0;
  for(let s=0;s<M;s++){
   let x=!s?1:0,y=s===all?1:0;
   for(const i of bits[s])if(a>>i&1)x+=d[s*N+i];
   for(const i of bits[all^s])if(!(a>>i&1))y+=st[(all^s)*N+i];
   if(s){j+=x*h[all^s];if(bits[s].length%2)o+=x*h[all^s];}
   if(s===all)c=x;h0+=x*y;
  }
  tab[l].set([h0,h[all],j,o,c],k);
 }
}
for(let l=1;l<=5;l++){
const a=tab[l],q=new Map();
for(let m=0;m<P;m++)if(a[5*m+4]===1)for(let r=0;r<15;r++){
 const n=m^(1<<r),p=m*5,t=n*5;
 if(a[t]===a[p]+2&&a.slice(p+1,p+5).every((z,i)=>z===a[t+i+1])){
  const key=Array.from(a.slice(p,p+5)).join(',');if(!q.has(key))q.set(key,{m,n,arc:arcs[r],number:0});q.get(key).number++;
 }
}
records[l]=[...q];
}
ok(records[2].length===1&&records[2][0][0]==='15,9,27,18,1'&&records[2][0][1].number===48&&records.every((v,i)=>i===2||v.length===0),'complete six-site signature census');
console.log('Unique six-site cut signature; 48 marked witnesses at fixed Q.');

}