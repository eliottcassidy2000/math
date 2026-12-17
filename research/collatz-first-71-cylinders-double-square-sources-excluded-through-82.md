# The two earliest 5/13 cylinders exclude two square rivals through cap 82

The [through-81 audit](https://github.com/eliottcassidy2000/abstract-structures/blob/592aa90f9cde26f555faf0731429450fedd98a95/research/collatz-first-71-cylinders-double-square-sources-excluded-through-81.md) leaves nine word pairs at reverse cap 82 on the two original length-71 cylinders. **All nine are impossible over the integers.** This holds whether or not one imposes the fine depth-64 dyadic word; it only concerns these two ternary cylinders, and it does not exclude an individual square rival or any ordinary shared join.

The useful elimination uses the *two rival squares*, before touching the chord Pell ray. For a common ternary cylinder write the rival values as b+a t and d+c t. After dividing both slopes by their gcd let i:j=a:c. If the rivals are squares r²,s², then `j r²−i s²=j b−i d=N₀`. The nine slope ratios give only three quadratic fields: √2, √3 and √6. Write ij=D k² and use X=j r, Y=k s. The rival Pell norm is `X²−DY²=jN₀`, which is quite small despite large branch addresses.

Keep only the **necessary** congruence `X²≡j² b mod j² a`, with modulus supported on 2 and 3. On each actual integral orbit find the exponent classes that meet it by lifting the square-root residue mark, digit by digit. After those marks, at an odd prime p≥5 compute `t=(X²−j²b)/(j²a) mod p` at the same admissible exponent. Check the two chord forms at this t. For each of the nine pairs it suffices to take the following primes in order; in the two mixed rows, 5 kills two raw orbits and 13 kills the other two.

| Rival lengths | i:j | N₀ | Final prime(s) |
| --- | --- | ---: | --- |
| 77,82 | 8:9 | 9 | 29 |
| 81,82 | 128:81 | 81 | 17 |
| 79,82 | 32:3 | 43 | 5 |
| 82,82 | 256:243 | 107 | 5 |
| 81,82 | 128:81 | 313 | 7 |
| 82,82 | 256:243 | 491 | 5 |
| 82,80 | 1024:243 | 1067 | 5,13 |
| 82,82 | 256:243 | 1067 | 5,13 |
| 74,82 | 3:1 | 6 | 127 |

The replay uses the [signed complete-quotient selector](https://github.com/eliottcassidy2000/math/blob/fc8db38b70abe691cad571d73f6c81570686ffed/research/collatz-two-length54-words-global-landing13-exclusion.md) to enumerate primitive norms after dividing out common square factors, with Y=0 checked separately. For p, exponent compatibility is the simultaneous CRT condition between its orbit period and the two marked periods at 2 and 3. This is the same shared-address lesson as the [joint-square conic archive card](https://github.com/eliottcassidy2000/abstract-structures/blob/ad3f0c55ae9628cbc030bdc17924158ca929024a/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md), but eliminating with the rival pair avoids any giant original chord unit. It differs from tracking a single square-rival extension on a fixed named chord orbit.

```js
const DATA=(()=>{


function census(R,r0,keep,rr,MM){
const X0=1019n+512n*3n**14n*BigInt(r0),S0=8192n*3n**14n,L=27584393904123n;
const P=[1n],Q=[1n];for(let i=0;i<R;i++){P.push(3n*P.at(-1));Q.push(2n*Q.at(-1));}
const mod=(a,m)=>(a%m+m)%m;
const out=[];let y0=X0,a0=S0;
for(let j=1;j<=13;j++){
 const odd=y0%2n===1n;
 if(a0%2n)throw Error("forward");
 y0=odd?(3n*y0+1n)/2n:y0/2n;a0=odd?3n*a0/2n:a0/2n;
 if(!keep.includes(j))continue;
 const hits=[], square=[];let n=0;
 function visit(y,a,r,M,d,w,tr){
if(tr&&!tr.hit&&!tr.some(Boolean))return;
 n++;const X=X0+S0*r,S=S0*M,h=X>=L?0n:(L-X+S-1n)/S;
 const Y=y+a*h,xx=X+S*h;
 if(d&&(a<S||Y<xx)){
 if(!(a<=S&&Y<xx))throw Error("height exception");
 hits.push([r,M,d,w,y,a]);if(square2(w))square.push([r,M,d,w,y,a]);
 }
 if(d===R)return;
 const l=R-d;
 if(a*Q[l]>=S*P[l]&&(Y+1n)*Q[l]>=(xx+1n)*P[l])return;
 if(d||odd)visit(2n*y,2n*a,r,M,d+1,w+"0",tr);
 if(!d&&odd)return;
 if(a%3n===0n){if(mod(y,3n)===2n)visit((2n*y-1n)/3n,2n*a/3n,r,M,d+1,w+"1",tr);}
 else {let i=0n;while(mod(y+a*i,3n)!==2n)i++;visit((2n*(y+a*i)-1n)/3n,2n*a,r+M*i,3n*M,d+1,w+"1",tr?.hit?tr:tr?tr[Number(i)]??[]:null);}
 }
 visit(y0+a0*rr,a0*MM,rr,MM,0,"",null);
 out.push({j,n,hits,square,X0,S0,y0,a0});
}
return out; }

function square2(w){
 const N=1n<<BigInt(w.length),i=(2n*N+1n)%3n===0n?(2n*N+1n)/3n:(N+1n)/3n;
 let x=0n;for(const c of w)x=c==="0"?2n*x%N:((2n*x-1n+N)*i)%N;
 if(!x)return true;let k=0,s=w.length;while(!(x&1n)){x>>=1n;k++;s--;}
 return k%2===0 && x%(1n<<BigInt(Math.min(s,3)))===1n;
}
const X0=1019n+512n*3n**14n*12n,S0=8192n*3n**14n;
const primes=[81,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101];
const square=primes.map(p=>new Set(Array.from({length:p},(_,i)=>BigInt(i*i%p))));
function paired(d,u){
 const [p,q]=census(d,12,[5,13],u,3n**28n),out=[],reject=Array(primes.length).fill(0);let both=0;
 for(const x of p.square)for(const y of q.square){const [r,M]=x[1]>=y[1]?x:y;
   if((x[0]-y[0])%(x[1]<y[1]?x[1]:y[1]))continue;
   both++;
   const T=[x,y].map(([s,m,d,w,b,a])=>[b+a*(r-s)/m,a*M/m]);
   const X=X0+S0*r,S=S0*M;
   T.push([(113n*X+85n)/32n,113n*S/32n],[(27875n*X+44143n)/8192n,27875n*S/8192n]);
   let j=0;for(;j<primes.length;j++){const p=BigInt(primes[j]);
    if(!Array.from({length:Number(p)},(_,i)=>BigInt(i)).some(k=>T.every(([b,a])=>square[j].has((b+a*k)%p))))break;}
   if(j<primes.length)reject[j]++;
   else out.push([String(r),String(M),x[2],y[2],x[3],y[3],T.map(a=>a.map(String))]);
 }
 return {both,reject,out};
}
function gcd(a,b){return b?gcd(b,a%b):a}
function squareRoot(x){let a=0n,b=x+1n;while(a+1n<b){const m=(a+b)/2n;if(m*m<=x)a=m;else b=m;}return a;}
function bounded(q){
 const [[b,a],[d,c]]=q[6].map(row=>row.map(BigInt)),g=gcd(a,c);
 const i=a/g,j=c/g,s=squareRoot(i),t=squareRoot(j);
 if(s*s!==i||t*t!==j)return null;
 const N=j*b-i*d,P=N<0n?-N:N;
 if(N===0n)return null;
 if(P<t*(b>0n?squareRoot(b):0n)+s*(d>0n?squareRoot(d):0n))return [String(i),String(j),String(N)];
 return null;
}


return [693064755647n,7208444259323n].flatMap((u,i)=>paired(82,u).out.filter(q=>!bounded(q)).map(q=>[i,...q]));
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

function rootmark(p,h,b){
 let j=0,B=b;while(j<h&&B%p===0n){B/=p;j++;}
 if(j===h)return [Math.ceil(h/2),[0n]];
 if(j%2)return [1,[]];
 let K=p,R=[];for(let i=0n;i<p;i++)if(i*i%p===mod(B,p))R.push(i);
 for(let k=1;k<h-j;k++){const M=K*p,T=[];for(const r of R)for(let i=r;i<M;i+=K)if(i*i%M===mod(B,M))T.push(i);R=T;K=M;}
 return [h-j/2,R.map(r=>r*p**BigInt(j/2))];
}
function lift(Z,U,D,p,h,R){let K=p,L=1n,S=[0n];
 while(pow(U,L,D,p).join()!=='1,0')L++;
 if(!R.length)return [L,[]];
 const same=(k,K)=>{const x=mul(Z,pow(U,k,D,K),D,K)[0];return R.some(r=>x===mod(r,K));};
 S=Array.from({length:Number(L)},(_,i)=>BigInt(i)).filter(k=>same(k,K));
 for(let j=1;j<h&&S.length;j++){
  K*=p;let M=L;while(pow(U,M,D,K).join()!=='1,0')M+=L;
  const T=[];for(const a of S)for(let i=a;i<M;i+=L)if(same(i,K))T.push(i);
  L=M;S=T;if(S.length>10000)throw Error('big fiber');
 }
 return [L,S];}

function test9(data){
 const out=[];
 for(const row of data){const [[b,a],[d,c],[f,e],[h,g0]]=row[7].map(R=>R.map(BigInt)),g=gcd(a,c),i=a/g,j=c/g,N0=j*b-i*d,N=j*N0,B=j*j*b,A=j*j*a, Fs=fs(i*j),D=Fs.reduce((r,[p,e])=>r*p**BigInt(e%2),1n),U=unit(D),R=reps(D,N);
 const sq=BigInt(Math.floor(Math.sqrt(Number(N))));if(sq*sq===N)R.push([sq,0n]);const F=fs(A);
 const refs=R.map(Z=>[Z,F.map(([p,k])=>{const [h,R]=rootmark(p,k,B);return lift(Z,U,D,p,h,R);})]);
 let remaining=refs.map(([Z,H],i)=>i),seen=[];
 for(let P=5;P<=127&&remaining.length;P++){const p=BigInt(P);if(!prime64(p))continue;
 const dead=[]; const inv=power(A,p-2n,p),square=x=>x===0n||power(x,(p-1n)/2n,p)===1n;
 for(const index of remaining){const [Z,H]=refs[index],Z0=Z.map(x=>mod(x,p));let W=Z0,L=1n;while(pow(U,L,D,p).join()!=='1,0')L++;
 const [P2,S2]=H[0], [P3,S3]=H[1],g2=gcd(P2,L),g3=gcd(P3,L),gg=gcd(P2,P3);let possible=false;
 const pairs=new Set;for(const u of S2)for(const v of S3)if(mod(u-v,gg)===0n)pairs.add(mod(u,g2)+':'+mod(v,g3));
 for(let j=0n;j<L;j++){const t=mod((W[0]*W[0]-B)*inv,p);if(pairs.has(j%g2+':'+j%g3)&&square(mod(f+e*t,p))&&square(mod(h+g0*t,p))){possible=true;break;}W=mul(W,U,D,p);}
 if(!possible)dead.push(index);
 }
 if(dead.length){seen.push([P,dead]);remaining=remaining.filter(x=>!dead.includes(x));}
 }
 out.push([seen,remaining]);}
return out;}

const ans=test9(DATA).map(([log,L])=>[log.map(([p,J])=>[p,J.length]),L.length]);
const want=[[[[29,2]],0],[[[17,2]],0],[[[5,2]],0],[[[5,2]],0],[[[7,2]],0],[[[5,2]],0],[[[5,2],[13,2]],0],[[[5,2],[13,2]],0],[[[127,1]],0]];
if(JSON.stringify(ans)!==JSON.stringify(want))throw Error(JSON.stringify(ans));
```
