# All integral 5/13 chord orbits exclude a landing-13 square source through 80

The [earlier all-word audit](https://github.com/eliottcassidy2000/math/blob/d60cc5916eda6c562cfed677f784c2b1762798f6/research/collatz-landing13-all-square-sources-excluded-through80-on-shared-chord-ray.md) used a particular positive Pell ray. This version rules out a smaller fresh square source at landing 13 through **80 inverse steps on every integral 5/13 chord orbit in the original depth-64 corridor**. No special ternary overlap cylinder is imposed. The ordinary fresh joins at length 71 remain valid.

On that corridor the step-13 square root is odd and x≡23547 mod 65536, as in the [complete dyadic analysis](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md). The two chords impose X²−125995Y²=−2281206375, where X is 27875 times the step-five root and Y is 80 times the step-13 root. Start with all sixteen [integral root-class representatives](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md), including the cases that an arbitrarily imposed unit stride could miss.

Compute the permitted exponent residues on each representative modulo 2^11 and 3^8 from the seed conditions and 16|Y. Only four representatives survive these necessary low marks. When checking another prime p, retain precisely the exponents in its unit cycle compatible with both of those modular conditions. The three exponent congruences are compatible iff they match pairwise modulo the corresponding gcds. This gives a safe set of seed residues **per integral representative**. For a tape with endpoint (A x+C)/D, reject a representative if every one of its seed residues makes the endpoint nonsquare at any tested prime. A different prime can reject a different orbit; one must never substitute a stationary residue from a particular orbit for all the others.

The all-word OEO search and height bound are the same as before. The prime bank through 241 leaves the following formal candidates:

| Inverse length | Tapes still alive | Final veto primes, in replay order |
|---:|---:|---|
| 65–76 | 0 | |
| 77 | 1 | 433 |
| 78 | 1 | 281 |
| 79 | 4 | 431,431,281,433 |
| 80 | 9 | 433,431,431,281,281,281,281,281,317 |

The final column finishes every remaining orbit of each tape. These are bounds for the indicated corridor and square-source test, not an unrestricted all-orbit descent theorem.

```js

const min=27584393904123n,n0=1019n, G=512n*3n**14n;
const P=Array.from({length:100},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));

const A0=[
 ["1101101101011",[5,10,12,13]],["1101101101101",[5,8,10]]
];
function run(word,keep,Lstart,Llast) {
 let a=1n,b=1n,c=0n,out=[];
 for(let j=1;j<=13;j++){
  const odd=word[j-1]==="1";
  if(odd){a*=3n;c=3n*c+b;}
  b*=2n;
  if(!keep.includes(j))continue;
  for(let L=Lstart;L<=Llast;L++){
   let visits=0,hits=[];
   const R=L-3;
   function go(k,h,C,s){
    visits++;
    const A=a*Q[k],D=b*P[h], t=R-k;
    if((A*n0+C)%gcd(A*G,D)!==0n)return;
    const Z=D*P[t];
    const d=8n*A*Q[t]-9n*Z, v=8n*(C+D)*Q[t]-15n*Z;
    if(d>=0n&&d*min+v>=0n)return;
    if(k===R) {
     const CC=8n*C-7n*D, DD=9n*D, AA=8n*A;
     if((AA*n0+CC)%gcd(AA*G,DD)===0n)leaf(L,s+'OEO',AA,CC,DD);
     return;
    }
    if(k||odd)go(k+1,h,2n*C,s+"E");
    if(k||!odd)go(k+1,h+1,2n*C-D,s+"O");
   }
   go(0,0,c,"");
   if(hits.length){out.push({j,L,visits,hits});}
   if(L===Llast&&!hits.length)out.push({j,L,visits,hits});
  }
 }
 return out;
}

const mod=(x,m)=>(x%m+m)%m;
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function factor(n){let out=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){let e=0;while(n%p===0n){n/=p;e++;}out.push([p,e]);}if(n>1n)out.push([n,1]);return out;}
function crt(x,m,y,p){let j=0n;while(mod(x+m*j,p)!==y)j++;return x+m*j;}
function roots(D,N){let roots=[0n],M=1n;for(const [p,e] of factor(N)){const l=[];const q=p**BigInt(e);for(let z=0n;z<q;z++)if(mod(z*z-D,q)===0n)l.push(z);roots=roots.flatMap(x=>l.map(y=>crt(x,M,y,q)));M*=q;}return roots;}
function cf(D,N,z){
 const S=BigInt(Math.floor(Math.sqrt(Number(D))));if(S*S>=D||(S+1n)**2n<=D)throw Error("sqrt");
 let P=-z,Q=N,h=1n,k=0n,H=0n,K=1n,i=0,seen=new Map,hits=[],small=N;
 for(;;){let key=[P,Q,i%2].join();if(seen.has(key))return {z,pre:seen.get(key),period:i-seen.get(key),hits,small};
 seen.set(key,i);
 let q=floor(P+S+(Q<0n?1n:0n),Q);
 [h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
 P=q*Q-P;Q=(D-P*P)/Q;
 const x=N*h+z*k,y=k,norm=x*x-D*y*y;
 if(norm!==(i%2?1n:-1n)*N*Q)throw Error("identity");
 if(norm===-N)hits.push([i,x,y]);
 const size=Q<0n?-Q:Q;if(size<small)small=size;
 i++;
 if(i>10000)throw Error("cycle");
 }}
function analyze([name,a,b,c]){
 const K=factor(a*b).reduce((s,[p,e])=>s*p**BigInt(Math.floor(e/2)),1n),D=a*b/K**2n,N=-a*c;
 let ds=[1n];for(const [p,e] of factor(N))ds=ds.flatMap(d=>Array.from({length:1+Math.floor(e/2)},(_,k)=>d*p**BigInt(k)));
 const tab=ds.map(d=>({d,states:roots(D,N/(d*d)).map(z=>cf(D,N/(d*d),z))}));
 return {name,a,b,c,K,D,N,tab,Xzero:N%D===0n};
}

const gcd=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;};
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}


const tt=analyze(["5,13",27875n,28928n,-81837n]), D=tt.D,U=unit(D);
const R=tt.tab.flatMap(({d,states})=>states.filter(s=>s.hits.length).map(s=>s.hits[0].slice(1).map(v=>v*d)));
function inv(a,m){a=mod(a,m);let b=m,x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("inv");return mod(x,m);}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
function lift(B,p,kmax,keep) {let m=1n,L=1,V=[0];
 for(let k=1;k<=kmax;k++){
  m*=p;let g=pow(U,BigInt(L),D,m),h=g,d=1;while(h.join()!=="1,0"){h=mul(h,g,D,m);if(++d>100)throw Error('order');}
  V=V.flatMap(t=>Array.from({length:d},(_,i)=>t+i*L)).filter(t=>keep(mul(B,pow(U,BigInt(t),D,m),D,m),k,m));L*=d;if(!V.length)break;
 }
 return [L,V];
}
const K=27875n**2n;
const base=(B,depth=8)=>[
 lift(B,2n,11,([x,y],k,m)=>!(y%([1n,2n,4n,8n,16n][Math.min(k,4)]))&&mod(x*x-K*((85n+113n*23547n)/32n),m)===0n),
 lift(B,3n,depth,([x],k,m)=>mod(32n*x*x-K*(85n+113n*1019n),m)===0n)
];
const gcdN=(a,b)=>b?gcdN(b,a%b):a;
function orbitRows(cap){
 let out=[];const keep=R.map(basePoint=>base(basePoint)).map(([U,V],i)=>[R[i],U,V]).filter(([r,U,V])=>U[1].length&&V[1].length);
 for(let pp=7;pp<=cap;pp++)if(pp!==223&&prime(pp)){
  const p=BigInt(pp),invQ=pp===113?0n:inv(27875n,p),invX=pp===113?inv(27875n,p):inv(113n,p),invY=pp===113?inv(80n,p):0n;
  const L=keep.map(([B,[a,I],[b,J]])=>{
   const s=B.map(x=>mod(x,p));let z=s,vals=[];do {const x=pp===113?mod((8192n*(z[1]*invY%p)**2n-44143n)*invX,p):mod((32n*(z[0]*invQ%p)**2n-85n)*invX,p);
    vals.push(x);z=mul(z,U,D,p);}while(z.join()!==s.join());
   const N=vals.length,ab=gcdN(a,b),an=gcdN(a,N),bn=gcdN(b,N);
   const AA=Array.from({length:N},(_,t)=>new Set(I.filter(i=>(i-t)%an===0).map(i=>i%ab)));
   const V=vals.filter((x,t)=>J.some(j=>(j-t)%bn===0&&AA[t].has(j%ab)));
   return [...new Set(V)];
  });
  out.push([p,L]);
 }
 return [keep.map(x=>x[0]),out];
}

const [kept,B]=orbitRows(241);
const all=(1<<kept.length)-1;
const checks=B.map(([p,V])=>{
 const q=Number(p), sq=new Uint8Array(q), g=new Uint8Array(q*q);
 for(let i=0;i<q;i++)sq[i*i%q]=1;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  let mask=0;for(let i=0;i<V.length;i++)if(V[i].some(x=>sq[(a*Number(x)+b)%q]))mask|=1<<i;
  g[a*q+b]=mask;
 }
 return [p,q,g];
});
const stats={};
function leaf(L,w,A,C,F){
 let m=all,last=0;const U=A*F,V=C*F;
 for(const [p,q,g] of checks){m&=g[Number(mod(U,p))*q+Number(mod(V,p))];if(!m){last=q;break;}}
 const t=stats[L]??{n:0,last:0,alive:[]};t.n++;t.last=Math.max(t.last,last);
 if(m)t.alive.push([w,String(A),String(C),String(F),m]); stats[L]=t;
}

for(let L=65;L<=80;L++)run("1101101101011",[13],L,L);
if(kept.length!==4||Object.values(stats).map(s=>s.alive.length).join()!=="0,0,0,0,0,0,0,0,0,0,0,0,1,1,4,9")throw Error('first bank');
const extra=orbitRows(433)[1].filter(([p])=>p>241n);
const primes=[];
for(const row of Object.values(stats))for(const [w,as,bs,ds,m0] of row.alive){
 let m=m0;const [A,C,F]=[as,bs,ds].map(BigInt);
 for(const [p,sets] of extra){
  const sq=new Set(Array.from({length:Number(p)},(_,i)=>BigInt(i*i)%p));
  sets.forEach((X,i)=>{if((m>>i&1)&&X.every(x=>!sq.has(mod((A*x+C)*F,p))))m^=1<<i;});
  if(!m){primes.push(Number(p));break;}
 }
 if(m)throw Error('uncovered tape '+w);
}
if(primes.join()!=="433,281,431,431,281,433,433,431,431,281,281,281,281,281,317")throw Error('second bank');

```
