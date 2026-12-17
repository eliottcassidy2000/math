# The low-17-bit one-triple branch excludes square rivals at landing 12 through 59

Keep the marked branch-12 seed and the forced congruence **x=89083 mod 2^17** from the genuine [one-triple 12/13 families](https://github.com/eliottcassidy2000/math/blob/840841155de7e0355bb16ecfcd51c1b27b73e3c4/research/collatz-landing12-13-one-triple-sharp-and-dyadic-register.md). On **all ternary addresses**, if both step-12 and step-13 chords are square, there is no fresh smaller square rival of reverse length at most **59** at landing 12. No restriction to the four first length-75 join cylinders is needed, and no ordinary rival is excluded. This complements the [through-78 check on those four narrower cylinders](https://github.com/eliottcassidy2000/math/blob/65d8dd46781863404b5e08e931f44af2b2b35733/research/littlewood-collatz-four-12-13-join-cylinders-square-source-excluded-through78.md).

Strip any final EE pairs of an even square source. An odd square source of length at least three must end OEO: ending OO is 3 mod 4, and ending EEO is 5 mod 8. Length one cannot descend from the step-12 landing because even the odd inverse has slope 2·6561/(3·4096)>1 and a positive offset. At length two only OO could have slope below one, and its endpoint is nonsquare. The [exact OEO height recurrence](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md) finds no formal word through 55 and finds 1,1,1,17 words at lengths 56–59.

The 56 and 57 candidates fail at 31² and 29². The length-58 survivor of the local screen has no integral orbit for X²−10657Y²=3106802162539468351. At length 59, nine of seventeen words fail the joint finite square screen. Seven further norms have no integral orbit. The last norm, X²−21314Y²=5158366186807929982, has two actual orbits; keeping the modest root marks mod 2^10 and 3^8 forces the landing-13 chord to **3 mod 7** on both. Therefore neither carries the second square chord.

The seed relation was used before testing: `x=(4096q²−13349)/10657` for q the first chord root, so the other chord requires `8192·10657 c²=27875(4096q²−13349)+44143·10657`. All three reads use one q. For the positive norm reduction and simultaneous phase test see the [through-56 landing-5 screen](https://github.com/eliottcassidy2000/math/blob/e160ab85af47ba9c22ca821231ffc0f573ce20fc/research/collatz-landing5-square-source-with-chord13-excluded-through56.md). The [surjective ternary ray proof](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md) explains why the result must not quietly assume a fixed ternary address.

```js
const replay=()=>{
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

const RAW=(()=>{
const min=27584393904123n,n0=BigInt(29386562555), G=2n**17n*3n**14n;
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


 return run(A0[0][0],[12],3,59).map(z=>[z.L,z.hits]);})();
const RR=RAW.map(([L,words])=>[L,words.map(([j,L,h,w,a,b,c,ka,kc,kd])=>{
 const B=BigInt(b),C=BigInt(c),A=BigInt(ka),K=BigInt(kc),D=BigInt(kd),J=BigInt(a)+B;
 const vals=[A*B,D*J,A*C-J*K],g=vals.reduce(gcd);
 return [w,...vals.map(v=>v/g)];
})]);


const row=[];
const num=27875n*4096n,off=-27875n*13349n+44143n*10657n,den=8192n*10657n;
const pp=Array.from({length:500},(_,i)=>i+5).filter(x=>prime64(BigInt(x)));
const SQ=pp.flatMap(p=>[p,...(p<70?[p*p]:[])]).map(p=>{const M=BigInt(p),R=[...new Set(Array.from({length:p},(_,i)=>i*i%p))],K=new Set(R.map(c=>Number(den*BigInt(c)%M)));return [M,R,R.filter(q=>K.has(Number(mod(num*BigInt(q)+off,M))))];});
for(const [L,T] of RR){const bad=[],left=[];
 for(const [w,a,b,N] of T){const hit=SQ.find(([p,S,Q])=>{const aa=Number(a%p),bb=Number(b%p),nn=Number(N%p),P=Number(p),K=new Set(S.map(z=>bb*z%P));return !Q.some(q=>K.has((aa*q-nn+P)%P));});
 if(hit)bad.push(Number(hit[0]));else left.push([w,...[a,b,N].map(String)]);
 }
 row.push([L,T.length,bad,left]);}

if(JSON.stringify(row.map(([L,n,b,z])=>[L,n,b.length,z.length]))!==JSON.stringify([[56,1,1,0],[57,1,1,0],[58,1,0,1],[59,17,9,8]]))throw Error('formal counts');if(row[0][2][0]!==961||row[1][2][0]!==841)throw Error('low veto');
const rows=row.map(([L,n,b,z])=>[L,z]),result=[];
function phase(z,u,D,m,f){let s=z.map(x=>mod(x,m)),a=s,n=0,L=[];do{if(f(a))L.push(n);n++;a=mul(a,u,D,m);}while(a.join()!==s.join());return [n,L];}
for(const [L,T] of rows)for(const [w,a,b,N0] of T){
 const e=L%2,M=2n**BigInt((L+e)/2), FF=fs(BigInt(b)*2n**BigInt(e)),s=FF.reduce((z,[p,k])=>z*p**BigInt(k>>1),1n),D=BigInt(b)*2n**BigInt(e)/(s*s),N=BigInt(N0)*2n**BigInt(e);if((N%2n?N:N/2n)>=2n**64n)throw Error('norm bound');
 const U=unit(D),J=reps(D,N);const kept=J.map(z=>{const x=phase(z,U,D,1024n,([x])=>!x),y=phase(z,U,D,6561n,([x,y])=>!y);let g=Number(gcd(BigInt(x[0]),BigInt(y[0])));return [z,x,y,x[1].some(i=>y[1].some(j=>(i-j)%g===0))];}).filter(z=>z[3]);
 const out=[];
 for(let P=5;P<=7&&kept.length;P++){const p=BigInt(P),den=8192n*10657n;if(!prime64(p)||den%p===0n)continue;
 const pat=new Set();
 for(const [z,[a,I],[b,J]] of kept){let x=z.map(v=>mod(v,p)),x0=x,h=1;while(pow(U,BigInt(h),D,p).join()!=='1,0')h++;
 const g1=Number(gcd(BigInt(a),BigInt(h))),g2=Number(gcd(BigInt(b),BigInt(h))),g3=Number(gcd(BigInt(a),BigInt(b)));
 const pair=new Set();for(const i of I)for(const j of J)if((i-j)%g3===0)pair.add(i%g1+':'+j%g2);
 for(let k=0;k<h;k++){if(pair.has(k%g1+':'+k%g2)){const q=x[0]*power(M,p-2n,p)%p;pat.add(mod((27875n*(4096n*q*q-13349n)+44143n*10657n)*power(den,p-2n,p),p));}x=mul(x,U,D,p);}
 }
 if([...pat].every(a=>power(a,(p-1n)/2n,p)===p-1n)){out.push([P,[...pat].map(Number)]);break;}
 }
 result.push([L,w,String(D),String(N),J.length,kept.length,out]);
}
return result;
};
const got=replay();
if(got.length!==9||got.some(x=>x[4]&&
 (x[3]!=='5158366186807929982'||x[4]!==2||x[5]!==2||JSON.stringify(x[6])!=='[[7,[3]]]')))throw Error('orbit census');
if(got.filter(x=>x[4]).length!==1)throw Error('marked survivor count');
for(const row of got){const N=BigInt(row[3]),r=BigInt(Math.floor(Math.sqrt(Number(N))));if([r-1n,r,r+1n].some(q=>q*q===N))throw Error('zero rival');}
```
