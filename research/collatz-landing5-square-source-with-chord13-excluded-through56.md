# Landing 5 cannot have a fresh square source through 56 if chord 13 is also square

The [sharp length-54 words](https://github.com/eliottcassidy2000/math/blob/fc8db38b70abe691cad571d73f6c81570686ffed/research/collatz-two-length54-words-global-landing13-exclusion.md) are not followed immediately by a compatible square source. On the coarse marked branch-12 progression, **through inverse length 56**, landing 5 cannot have a smaller fresh **square** source when the chords at both landings 5 and 13 are integer squares. This does not exclude any ordinary source, any longer length, or a square source at a different landing. In particular it does not touch the [genuine ordinary shared joins at 71](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md).

The [existing through-53 audit](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md) and the length-54 veto handle the shorter words. Strip any trailing EE pairs from even square sources; a qualifying source then ends odd and the necessary OEO filter applies. At lengths 55 and 56 this leaves 20 and 21 formal odd words. Joint computation with chord 13 at odd primes through 1000 and prime squares below 10,000 leaves respectively seven and eight. After enumerating positive norm orbits and imposing just the truncated root marks X=0 mod 1024 and Y=0 mod 6561, only these three norms remain:

| Length | D | N | Integral classes after the separate truncated marks | Final prime | Entire allowed chord-13 residue set |
|---|---:|---:|---:|---:|---|
| 55 | 226 | 630717435320394190 | 2 | 17 | {7} |
| 55 | 226 | 656942517099947470 | 2 | 19 | {13} |
| 56 | 339 | 975160211992343221 | 2 | 17 | {7} |

In the last step the two truncated marks and the final prime use **one and the same exponent**. The listed residues are nonsquares. This uses the [continued-fraction orbit certification of the length-54 screen](https://github.com/eliottcassidy2000/math/blob/fc8db38b70abe691cad571d73f6c81570686ffed/research/collatz-two-length54-words-global-landing13-exclusion.md), the [signed norm distinction](https://github.com/eliottcassidy2000/math/blob/a83b5325b8aad7b70f184ffb09390ca4e6d862f7/research/ramanujan-collatz-shared-chords-through-67-and-a-signed-pell-veto.md), and the [shared phase principle](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md). Only the square roots of the chord and source share a seed; these are not independent draws.

## Replay

The first enumeration is the earlier inverse recurrence restricted to the branch-12 landing-5 words. To reduce a positive norm orbit, divide by a possible common square divisor of the norm, take a root of D mod the resulting primitive norm, and use the exact signed complete-quotient recurrence. The closest-approximation argument in the linked length-54 proof ensures that each orbit has a representative this way. Conjugation reverses the full orbit and leaves the X-based mark and chord read unchanged.

```js
const raw=(()=>{

const min=27584393904123n,n0=1019n, G=512n*3n**14n;
const P=Array.from({length:100},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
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
     if((AA*n0+CC)%gcd(AA*G,DD)===0n)hits.push([j,L,h+2,s+"OEO",a.toString(),b.toString(),c.toString(),AA.toString(),CC.toString(),DD.toString()]);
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


return run(A0[0][0],[5],55,56).map(z=>[z.L,z.hits]);
})();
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
 if(norm===N)hits.push([i,x,y]);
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


function prime64(n){if(n<2n)return false;let d=n-1n,k=0;while(!(d&1n)){d>>=1n;k++;}
 return [2n,325n,9375n,28178n,450775n,9780504n,1795265022n].every(a=>{if(a%n===0n)return true;let x=power(a,d,n);if(x===1n||x===n-1n)return true;for(let i=1;i<k;i++){x=x*x%n;if(x===n-1n)return true;}return false;});
}
function power(a,e,n){let r=1n;for(a=mod(a,n);e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r;}
function sqrt(a,p) {a=mod(a,p);if(a===0n)return 0n;if(power(a,(p-1n)/2n,p)!==1n)return null;if(p%4n===3n)return power(a,(p+1n)/4n,p);let q=p-1n,s=0;while(!(q&1n)){q>>=1n;s++;}let z=2n;while(power(z,(p-1n)/2n,p)!==p-1n)z++;let c=power(z,q,p),r=power(a,(q+1n)/2n,p),t=power(a,q,p),m=s;while(t!==1n){let i=0,x=t;while(x!==1n){x=x*x%p;i++;}let b=power(c,1n<<BigInt(m-i-1),p);r=r*b%p;t=t*b*b%p;c=b*b%p;m=i;}return r;}
function rootBy(D,fs) {let R=[0n],M=1n;for(const [p,e] of fs){if(!prime64(p))throw Error('prime'); const g=sqrt(D,p); if(g===null)return [];let local=[...new Set([g,mod(-g,p)])],Q=p;for(let i=1;i<e;i++){let tmp=[];for(const x of local)for(let j=0n;j<p;j++)if((x+Q*j)**2n%(Q*p)===D%(Q*p))tmp.push(x+Q*j);local=tmp;Q*=p;}
const inv=power(M,Q/p*(p-1n)-1n,Q);R=R.flatMap(r=>local.map(l=>r+M*mod((l-r)*inv,Q)));M*=Q;}return R;}

function rho(n){if(n%2n===0n)return 2n;if(n%3n===0n)return 3n;if(prime64(n))return n;for(let c=1n;;c++){let x=2n,y=2n,d=1n;const f=x=>(x*x+c)%n;for(let i=0;i<300000&&d===1n;i++){x=f(x);y=f(f(y));d=gcd(x-y,n);}if(d>1n&&d<n)return d;}}
function fac(n){if(n===1n)return [];const q=rho(n);return q===n?[n]:[...fac(q),...fac(n/q)];}
function fs(n){const a=fac(n),p=[...new Set(a)].sort((x,y)=>x<y?-1:1);return p.map(q=>[q,a.filter(x=>x===q).length]);}
function reps(D,N){const figs=fs(N);let ds=[1n];for(const [p,e] of figs)ds=ds.flatMap(d=>Array.from({length:1+Math.floor(e/2)},(_,k)=>d*p**BigInt(k)));
 const S=[];
 for(const d of ds){const f=figs.map(([p,e])=>{let v=d;while(v%p===0n){v/=p;e-=2;}return[p,e]}).filter(x=>x[1]>0);
 for(const z of rootBy(D,f)){const C=cf(D,N/(d*d),z).hits.find(([,x,y])=>gcd(x,y)===1n);if(C)S.push([d*C[1],d*C[2]]);}
 }return S;}
function orb(T,F,D,m,f){let a=T.map(x=>mod(x,m)),b=a,j=0;
 do {if(f(a,j++))return true;a=mul(a,F,D,m);if(j>1000000)throw Error('period');}while(String(a)!==String(b));return false;}

function phase(z,u,D,m,f){let s=z.map(x=>mod(x,m)),a=s,n=0,L=[];do{if(f(a))L.push(n);n++;a=mul(a,u,D,m);}while(a.join()!==s.join());return [n,L];}
const wanted=[[55,20,7],[56,21,8]], profiles=[];
const pp=Array.from({length:998},(_,i)=>i+3).filter(p=>p>=5&&prime64(BigInt(p)));
const mods=pp.flatMap(p=>p<100?[p,p*p]:[p]).map(p=>{
 const sq=[...new Set(Array.from({length:p},(_,i)=>i*i%p))],H=new Set(sq.map(x=>28928*x%p));
 return [p,sq,sq.filter(x=>H.has((27875*x+81837)%p))];
});
for(const [L,W] of raw){let count=0;
 for(const [j,L0,h,w,a0,b0,c0,A0,C0,D0] of W){
 const a=BigInt(a0),b=BigInt(b0),c=BigInt(c0),A=BigInt(A0),C=BigInt(C0),D=BigInt(D0),J=a+b;
 let vals=[A*b,D*J,A*c-J*C],g=vals.reduce(gcd);vals=vals.map(v=>v/g);const [l,r,n]=vals;
 if(mods.some(([p,sq,Q])=>{const q=BigInt(p),a=Number(l%q),b=Number(r%q),c=Number(n%q),S=new Set(sq.map(x=>b*x%p));return !Q.some(x=>S.has((a*x-c+p)%p));}))continue;
 count++;
 const i=l.toString(2).length-1,e=i%2;
 if(l!==2n**BigInt(i))throw Error('leading power');
 const M=2n**BigInt((i+e)/2), K=fs(r*2n**BigInt(e)).reduce((a,[p,e])=>a*p**BigInt(e%2),1n), N=n*2n**BigInt(e);
 if(N>=2n**64n||N<=0n)throw Error('norm size');
 const sqr=BigInt(Math.floor(Math.sqrt(Number(N))));
 if([sqr-1n,sqr,sqr+1n].some(x=>x*x===N))throw Error('zero Y');
 const U=unit(K),R=reps(K,N);
 const kept=R.map(z=>[z,phase(z,U,K,1024n,([x])=>!x),phase(z,U,K,6561n,([x,y])=>!y)]).filter(([z,a,b])=>a[1].length&&b[1].length);
 if(!kept.length)continue;
 const P=N===656942517099947470n?19n:17n,total=new Set();
 for(const [z,[a,I],[b,J]] of kept){
 const [h,H]=phase(z,U,K,P,()=>true);let v=z.map(x=>mod(x,P));
 const g1=Number(gcd(BigInt(a),BigInt(h))),g2=Number(gcd(BigInt(b),BigInt(h))),g3=Number(gcd(BigInt(a),BigInt(b)));
 for(const j of H){if(I.some(i=>(i-j)%g1===0&&J.some(k=>(k-j)%g2===0&&(i-k)%g3===0))){
 const q=v[0]*power(M,P-2n,P)%P;
 total.add(mod((27875n*q*q+81837n)*power(28928n,P-2n,P),P));}v=mul(v,U,K,P);}
 }
 if(!total.size||[...total].some(x=>power(x,(P-1n)/2n,P)!==P-1n))throw Error('surviving orbit');
 profiles.push([L,String(K),String(N),kept.length,Number(P),[...total].map(Number)]);
 }
 if(JSON.stringify([L,W.length,count])!==JSON.stringify(wanted.shift()))throw Error('word counts');
}
if(JSON.stringify(profiles)!==JSON.stringify([[55,'226','630717435320394190',2,17,[7]],[55,'226','656942517099947470',2,19,[13]],[56,'339','975160211992343221',2,17,[7]]]))throw Error(JSON.stringify(profiles));
```
