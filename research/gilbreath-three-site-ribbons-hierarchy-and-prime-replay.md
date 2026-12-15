# Three-site Gilbreath ribbons

Extend the [persistent pair method](https://github.com/eliottcassidy2000/math/blob/434a2d6c2aabba4fb9ff29c54c44a963a2eafa3a/research/gilbreath-centered-pair-ribbons-shared-input-and-exact-layer.md). Join adjacent width-k tuples on their k−1 common coordinates; difference the resulting k+1 word; accept its width-k output only if each local centered screen passes. Use products of the same depth-two screens to initialize every width. The actual tuple survives by induction. Each contiguous width-(k−1) restriction of a retained width-k tuple survives in the smaller bank: restrict the parent tuples to the pieces generating that output and apply induction. Report the intersection of all window projections at each site, so the reports decrease with width when those windows exist. The width-three pass takes O(N(H+1)^4) elementary operations under height cap H and can index tuples by the two shared labels.

**Replay:** odd primes below 100,000, depths 3–48. Compared to the unpruned persistent pair ribbon using the same seeds, width three lowers 213,623 upper bounds and certifies 29,003 additional cells as ≤1. The first such cell uses 389,397,401,409,419,421,431: pairs give {0,2}, triples give {0}. Actual values were checked at each tested cell. This is a finite comparison, not an infinite-wall bound or a comparison against all possible global pruning rules.

~~~js

function test(N,D){
const a=new Uint8Array(N),p=[];for(let i=2;i<N;i++)if(!a[i]){if(i>=3)p.push(i); if(i*i<N)for(let j=i*i;j<N;j+=i)a[j]=1;}const z=p.slice(1).map((x,i)=>(x-p[i])/2);
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
function S(t,i){let l=99999,u=0,h=0,b=0;for(let j=0;j<=t;j++){const x=z[i+j];l=Math.min(l,x);u=Math.max(u,x);h=g(h,x-z[i]);if((j&t)===j)b^=x;}if(!h)return new Set([0]);const r=new Set();for(let y=(b&(h&-h))?h:0;y<=u-l;y+=2*h)r.add(y);return r;}
let ref=null,pair=null,kept=null,tr=null,actual=z,C=[0,0,0,0,0,0,0,0],ex=[];
const H=1+Math.max(...z),H2=H*H,U=x=>Math.floor(x/H),V=x=>x%H;
function step(B,F,clean){const P=[];for(let i=0;i<F.length-1;i++){
const Y=new Map(),R=new Set();for(const q of B[i+1]){const y=U(q);if(!Y.has(y))Y.set(y,[]);Y.get(y).push(V(q));}for(const q of B[i]){const x=U(q),y=V(q),d=Math.abs(x-y);if(!F[i].has(d))continue;for(const z of (Y.get(y)??[])){const e=Math.abs(y-z);if(F[i+1].has(e))R.add(d*H+e);}}P.push([...R]);}if(clean){
for(let i=1;i<P.length;i++){const r=new Set(P[i-1].map(V));P[i]=P[i].filter(q=>r.has(U(q)));}
for(let i=P.length-2;i>=0;i--){const r=new Set(P[i+1].map(U));P[i]=P[i].filter(q=>r.has(V(q)));}}
return P;}
function marg(B){const r=[new Set(B[0].map(U))];for(let i=0;i<B.length;i++){let s=new Set(B[i].map(V));if(i+1<B.length){let p=new Set(B[i+1].map(U));s=new Set([...s].filter(v=>p.has(v)));}r.push(s);}return r;}
for(let t=1;t<=D;t++){actual=actual.slice(1).map((v,i)=>Math.abs(v-actual[i]));if(t<2)continue;const F=actual.map((_,i)=>S(t,i));if(t===2){ref=F;pair=F.slice(0,-1).map((x,i)=>[...x].flatMap(a=>[...F[i+1]].map(b=>a*H+b)));kept=pair;tr=F.slice(0,-2).map((s,i)=>[...s].flatMap(x=>[...F[i+1]].flatMap(y=>[...F[i+2]].map(z=>x*H2+y*H+z))));continue;}
ref=F.map((R,i)=>{let T=new Set();for(const a of ref[i])for(const b of ref[i+1]){const c=Math.abs(a-b);if(R.has(c))T.add(c);}return T;});

pair=step(pair,F,false);
const T=[];for(let i=0;i<F.length-2;i++){
let index=new Map(),s=new Set();for(const w of tr[i+1]){let k=Math.floor(w/H);if(!index.has(k))index.set(k,[]);index.get(k).push(w%H)}
for(const w of tr[i]){
let x=Math.floor(w/H2),y=Math.floor(w/H)%H,z=w%H;
let a=Math.abs(x-y),b=Math.abs(y-z);if(!F[i].has(a)||!F[i+1].has(b))continue;
for(const q of index.get(w%H2)??[]){let d=Math.abs(z-q);if(F[i+2].has(d))s.add(a*H2+b*H+d)}
}T.push([...s])}
tr=T;const M=marg(pair),K=M.map((s,i)=>{let r=null;for(let j=Math.max(0,i-2);j<Math.min(tr.length,i+1);j++){let a=new Set(tr[j].map(w=>Math.floor(w/(H**(2-i+j)))%H));r=r===null?a:new Set([...r].filter(v=>a.has(v)))}return r;});
for(let i=0;i<ref.length;i++){if(!K[i].has(actual[i])||[...K[i]].some(x=>!M[i].has(x))||[...M[i]].some(x=>!ref[i].has(x)))throw [t,i];
for(const [j,x,y] of [[0,ref[i],M[i]],[4,M[i],K[i]]]){
const u=Math.max(...x),v=Math.max(...y);C[j]+=(x.size>y.size);C[j+1]+=u>v;C[j+2]+=(u>1&&v<=1);C[j+3]+=(Math.min(...x)<Math.min(...y));
if((u>v&&!ex[j])||(u>1&&v<=1&&!ex[j+2])){const w=[t,i,p.slice(i,i+t+2),[...x],[...y],actual[i]];if(u>v&&!ex[j])ex[j]=w;if(u>1&&v<=1&&!ex[j+2])ex[j+2]=w;}
}}
}return {C,ex};}


const r=test(100000,48);
console.log(JSON.stringify(r));
if(JSON.stringify(r.C)!==JSON.stringify([330039,329705,19549,100,213818,213623,29003,22]))throw Error("counts");
~~~
