
function test(N,D){
const a=new Uint8Array(N),p=[];for(let i=2;i<N;i++)if(!a[i]){if(i>=3)p.push(i); if(i*i<N)for(let j=i*i;j<N;j+=i)a[j]=1;}const z=p.slice(1).map((x,i)=>(x-p[i])/2);
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
function S(t,i){let l=99999,u=0,h=0,b=0;for(let j=0;j<=t;j++){const x=z[i+j];l=Math.min(l,x);u=Math.max(u,x);h=g(h,x-z[i]);if((j&t)===j)b^=x;}if(!h)return new Set([0]);const r=new Set();for(let y=(b&(h&-h))?h:0;y<=u-l;y+=2*h)r.add(y);return r;}
let back=null,oldF=null, ref=null,pair=null,kept=null,actual=z,C=[0,0,0,0,0,0,0,0],ex=[];
const H=1+Math.max(...z),U=x=>Math.floor(x/H),V=x=>x%H;
function step(B,F,clean){const P=[];for(let i=0;i<F.length-1;i++){
const Y=new Map(),R=new Set();for(const q of B[i+1]){const y=U(q);if(!Y.has(y))Y.set(y,[]);Y.get(y).push(V(q));}for(const q of B[i]){const x=U(q),y=V(q),d=Math.abs(x-y);if(!F[i].has(d))continue;for(const z of (Y.get(y)??[])){const e=Math.abs(y-z);if(F[i+1].has(e))R.add(d*H+e);}}P.push([...R]);}if(clean){
for(let i=1;i<P.length;i++){const r=new Set(P[i-1].map(V));P[i]=P[i].filter(q=>r.has(U(q)));}
for(let i=P.length-2;i>=0;i--){const r=new Set(P[i+1].map(U));P[i]=P[i].filter(q=>r.has(V(q)));}}
return P;}
function marg(B){const r=[new Set(B[0].map(U))];for(let i=0;i<B.length;i++){let s=new Set(B[i].map(V));if(i+1<B.length){let p=new Set(B[i+1].map(U));s=new Set([...s].filter(v=>p.has(v)));}r.push(s);}return r;}
for(let t=1;t<=D;t++){actual=actual.slice(1).map((v,i)=>Math.abs(v-actual[i]));if(t<2)continue;const F=actual.map((_,i)=>S(t,i));if(t===2){ref=F;oldF=F;pair=F.slice(0,-1).map((x,i)=>[...x].flatMap(a=>[...F[i+1]].map(b=>a*H+b)));kept=pair;continue;}
let newer=F.map((R,i)=>{let T=new Set();
if(t>=4){for(const x of back[i])for(const y of back[i+1])for(const z of back[i+2]){
const a=Math.abs(x-y),b=Math.abs(y-z),c=Math.abs(a-b);if(ref[i].has(a)&&ref[i+1].has(b)&&R.has(c))T.add(c);}}
else for(const a of ref[i])for(const b of ref[i+1]){const c=Math.abs(a-b);if(R.has(c))T.add(c);}return T;});back=ref;ref=newer;
pair=step(pair,F,false);kept=step(kept,F,true);const M=marg(pair),K=marg(kept);
for(let i=0;i<ref.length;i++){if(!K[i].has(actual[i])||[...K[i]].some(x=>!M[i].has(x))||[...M[i]].some(x=>!ref[i].has(x)))throw [t,i];
for(const [j,x,y] of [[0,ref[i],M[i]],[4,M[i],K[i]]]){
const u=Math.max(...x),v=Math.max(...y);C[j]+=(x.size>y.size);C[j+1]+=u>v;C[j+2]+=(u>1&&v<=1);C[j+3]+=(Math.min(...x)<Math.min(...y));
if((u>v&&!ex[j])||(u>1&&v<=1&&!ex[j+2])){const w=[t,i,p.slice(i,i+t+2),[...x],[...y],actual[i]];if(u>v&&!ex[j])ex[j]=w;if(u>1&&v<=1&&!ex[j+2])ex[j+2]=w;}
}}
}return {C,ex};}

const x=test(100000,48);
require("node:assert/strict").deepEqual(x.C,[19740,19666,2031,12,0,0,0,0]);
console.log(JSON.stringify(x));
