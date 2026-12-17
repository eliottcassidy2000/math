# Exact fixed-prime costs for the dyadic-only 72/70 Collatz prefix cuts

The [dyadic-only suffix check](https://github.com/eliottcassidy2000/math/blob/77091ae8fc1e9a86d5442d3adc25da0afec9b27f/research/collatz-83-dyadic-prime-menu-sharp-prefix-cutoffs-72-70.md) cuts the two length-83 residual tapes at prefixes 72 and 70, without using a ternary exponent mark or the original odd-prime Pell mark. Among primes from 5 through 150,000, here are the exact minima for a fixed bank at those cut depths:

| Odd-count requirement | First cut | Second cut | One common bank |
|---|---:|---:|---:|
| Any meeting the slope bound | 11 | 12 | **14** |
| Exactly 54 | 8 | 8 | **11** |

The **unique** common 14-prime bank for free odd count is `7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071`. At fixed 54 one optimal common bank is `7,127,769,2017,2521,4801,5119,8191,51199,52609,131071`. The second branch can be cut with a ceiling of 51,199, but at that ceiling it needs one extra prime under either odd-count rule. To attain either of its minimum bank sizes, the least ceiling is 52,609. This prices the no-ternary test separately from the [shorter linked 67/65 cuts](https://github.com/eliottcassidy2000/math/blob/664f66ec1fcf17194e71a4fe31e8764e40bf0b6d/research/hardy-collatz-width83-prefix-67-65-minimum-small-prime-bank.md), which allow ternary marks.

There are 166 and 170 suffixes after the dyadic endpoint guard, with free odd count. Each bank prime is a bit mask of the suffixes it kills after projecting just the old dyadic exponent addresses; 227 primes have a nonempty mask. Exact cover search discards subset masks, forces masks at any row with one remaining possibility, and branches on a least-option remaining suffix. Pairwise disjoint sets of eligible primes give a valid lower bound on extra reads. Uniqueness is checked by removing each prime of the attaining bank from the *original* mask inventory and rerunning the optimum, so mask domination cannot create a false uniqueness result. The same distinction appeared in the [late Gilbreath audit](https://github.com/eliottcassidy2000/math/blob/85fc53eb6419319c60706db2fee9e00831079414/research/gilbreath-756-776-late-offset-packing-gap-five-survivors.md): availability, a fixed bank, and independent witnesses are different counts. This is a finite suffix-pruning result, not a proof of descent.

```js
const [ROWS,MASKS]=(()=>{

const v_mod=(v,n)=>(v%n+n)%n;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("v_inv");return v_mod(u,m);};
const D=16n,A=27n,R=2944409909n,J=3n**20n,P=14755320499n,K=92064214136n,E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function make(p,d,t){
 let q=3**(t+1), bucket=Array.from({length:q},()=>[]), pairs=E.flatMap(e=>S.filter(s=>(e-s)%2===0).map(s=>[e,s]));
 let D1=g(N,d),D2=g(131072,d), d3=2*3**t, eff=g(d,d3); 
 let orbit=[],a=1,b=1,u=1,v=1;
 for(let e=0;e<d3;e++){orbit.push(v*v%q);[u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];}
 if (u!==1||v!==1)throw Error('3 period');
 // Exponents must agree modulo 2 as well as the public marks. Group by p-phase and enumerate each possible q-phase.
 let by=Array.from({length:eff},()=>[]);
 orbit.forEach((x,e)=>by[e%eff].push(x));
 for(let j=0;j<eff;j++)by[j]=[...new Set(by[j])];
 let phase=0;
 for(let e=0;e<d;e++){
 if(pairs.some(([r,s])=>(e-r)%D1===0&&(e-s)%D2===0)){
   phase++;for(let x of by[e%eff])bucket[x].push([e,b*b%p]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error('p period');
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,d,q,t,bucket,phase,eff,D1,D2,sq};
}
function check(BK,L,h,c){
 let H=3n**BigInt(h), ca=A*(2n**BigInt(L)+H),co=c-7n*H;
 let w=ca*R+D*co; if(w%(A*J))throw Error('unpinned');const q=BigInt(BK.q);
 let z=v_mod(-w/(A*J)*v_inv(ca/A,q),q);
 let x=Number(v_mod(((P*R-K)/J+P*z)*v_inv(8n,q),q)), p=BigInt(BK.p);
 let F=H*D*P,u=Number(v_mod(F*8n*J*ca,p)),v=Number(v_mod(F*(ca*K+D*co*P),p));
 return [x,BK.bucket[x].map(([e,y])=>[e,(u*y+v)%BK.p]),BK.bucket[x].some(([e,y])=>BK.sq[(u*y+v)%BK.p])];
}

const rr=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];

const B1=make(82241,82242,3),B2=make(139969,139968,7);
const pow3=Array.from({length:90},(_,i)=>3n**BigInt(i));
function dyad(L,h,c){
 const H=pow3[h],ca=27n*(2n**BigInt(L)+H),co=c-7n*H;
 if(!co)throw Error("zero");let v=0;for(let a=co;!(a&1n);a>>=1n)v++;
 for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){
  let t=3*k-4,N=t+3;
  let z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z)return true;
  let s=0;while(!(z&1n)){s++;z>>=1n;}if(!(s%2)&&(z*H&((1n<<BigInt(Math.min(3,N-s)))-1n))===1n)return true;
 }return false;
}

const cap=150000,sv=new Uint8Array(cap+1),ps=[];for(let p=2;p<=cap;p++)if(!sv[p]){if(p>=5)ps.push(p);for(let i=p*p;i<=cap;i+=p)sv[i]=1;}
const md=(a,p)=>(a%p+p)%p;
function pow(a,n,p){let x=1;for(a=md(a,p);n;n=n>>1,a=a*a%p)if(n&1)x=x*a%p;return x;}
function mul([a,b],[c,d],p){return [(a*c+6*b*d)%p,(a*d+b*c)%p];}
function eu(n,p){let a=[1,0],b=[5,2];for(;n;n>>=1,b=mul(b,b,p))if(n&1)a=mul(a,b,p);return a;}
const meta=ps.map(p=>{const d=p-(pow(6,(p-1)/2,p)===1?1:-1),g0=g(d,131072),e=[...new Set(S.map(s=>s%g0))];return [p,d,g0,e,e.map(x=>mul([1,1],eu(x,p),p)),eu(g0,p)];});
const cache=new Map;
function smallest(h,c){const key=h+':'+c;if(cache.has(key))return cache.get(key);
 const H=pow3[h],F=16n*H*P,a=27n*((1n<<83n)+H),b=c-7n*H,U=F*8n*J*a,V=F*(a*K+16n*b*P);
 for(const [p,d,g0,e,star,step] of meta){const q=BigInt(p),u=Number(v_mod(U,q)),v=Number(v_mod(V,q));let ok=false;
 for(let i=0;i<e.length&&!ok;i++){let z=star[i];for(let n=e[i];n<d;n+=g0){const R=(u*(z[1]*z[1]%p)+v)%p;if(!R||pow(R,(p-1)/2,p)===1){ok=true;break;}z=mul(z,step,p);}}
 if(!ok){cache.set(key,p);return p;}}
 cache.set(key,null);return null;}
function run(w,j,fixed){let h=0,c=-14n;
 for(let i=1;i<j;i++){c*=2n;if(w[i]==="1")c-=pow3[h++];}
 const L=[];function dfs(k,h,c,s){if((fixed&&(h>54||h+k<54))||h+k<53)return;
 if(!k){if(dyad(83,h,c))L.push([s,h,smallest(h,c)]);return;}
 dfs(k-1,h,2n*c,s+"0");dfs(k-1,h+1,2n*c-pow3[h],s+"1");}
 dfs(83-j,h,c,"");return L;}

const DATA=[[0,72,run(rr[0].t[4],72,false)],[1,70,run(rr[1].t[4],70,false)]],ROWS=[];
for(const [i,j,L] of DATA){for(const [s,h] of L){
const w=rr[i].t[4].slice(0,j)+s;let c=-14n,k=0;for(const b of w.slice(1)){c*=2n;if(b==='1')c-=pow3[k++];}
if(h!==k)throw Error('odd count');
const H=pow3[h],F=16n*H*P,a=27n*((1n<<83n)+H),b=c-7n*H;
ROWS.push([F*8n*J*a,F*(a*K+16n*b*P),i,h,s]);}}
const masks=[];
for(const [p,d,g0,e,star,step] of meta){
 const q=BigInt(p),coeff=ROWS.map(([U,V])=>[Number(v_mod(U,q)),Number(v_mod(V,q))]);
 let mask=0n;
 for(let j=0;j<ROWS.length;j++){const [u,v]=coeff[j];let ok=false;
  for(let i=0;i<e.length&&!ok;i++){let z=star[i];for(let n=e[i];n<d;n+=g0){const r=(u*(z[1]*z[1]%p)+v)%p;if(!r||pow(r,(p-1)/2,p)===1){ok=true;break;}z=mul(z,step,p);}}
  if(!ok)mask|=1n<<BigInt(j);
 }
 if(mask)masks.push([p,String(mask)]);
}
return [ROWS.map(r=>r.slice(2)),masks];

})();

function solve(Q,n,target,cap){
 const pop=m=>m.toString(2).replaceAll('0','').length;
 const pbits=[];for(let j=0;j<n;j++)if((1n<<BigInt(j))&target)pbits.push(1n<<BigInt(j));
 const B0=Q.filter(z=>z[0]<=cap).map(([p,m])=>[p,BigInt(m)&target]).filter(x=>x[1]);
 const U=B0.reduce((a,[p,m])=>a|m,0n);if(U!==target)return null;
 const B1=[...new Map(B0.slice().reverse().map(([p,m])=>[m,[p,m]])).values()];
 B1.sort((x,y)=>pop(y[1])-pop(x[1])||x[0]-y[0]);
 const B=B1.filter(([p,m],i)=>!B1.slice(0,i).some(([q,z])=>(m&z)===m));
 const by=pbits.map(t=>[t,B.filter(([p,m])=>m&t)]);
 let forced=[];let used=0n;for(const [t,a] of by)if(a.length===1&&!forced.includes(a[0][0])){forced.push(a[0][0]);used|=a[0][1];}
 let W=target&~used, best=forced.slice();for(let L=W;L;){const [p,m]=B.reduce((x,y)=>pop(x[1]&L)>=pop(y[1]&L)?x:y);best.push(p);L&=~m;}
 const reb=by.filter(([t])=>t&W).sort((a,b)=>a[1].length-b[1].length);
 const bm=B.map(([p])=>p);
 let cnt=0;const memo=new Map();
 function dfs(L,rows){
  if(!L){if(rows.length+forced.length<best.length)best=forced.concat(rows);return;}
  if((memo.get(L)??Infinity)<=rows.length)return;memo.set(L,rows.length);
  if(rows.length+forced.length+1>=best.length)return;
  let cover=0n,k=0;for(const [t,A] of reb)if(L&t){let z=0n;for(const [p] of A)z|=1n<<BigInt(bm.indexOf(p));if(!(z&cover)){cover|=z;k++;}}
  if(rows.length+forced.length+k>=best.length)return;
  const [t,A]=reb.find(([t])=>t&L);for(const [p,m] of A.slice().sort((x,y)=>pop(y[1]&L)-pop(x[1]&L)))dfs(L&~m,[...rows,p]);cnt++;
 }
 dfs(W,[]);
 return {best:best.sort((a,b)=>a-b),forced,B:B.length,cnt};
}

const T=f=>ROWS.reduce((m,r,i)=>f(r)?m|(1n<<BigInt(i)):m,0n),want=[[11,12,14],[8,8,11]];
if(ROWS.length!==336||MASKS.length!==227)throw Error('mask census');
for(const f of [false,true])for(let j=0;j<3;j++){
 const H=T(r=>(j===2||j===r[0])&&(!f||r[1]===54));
 const B=solve(MASKS,ROWS.length,H,150000);if(!B||B.best.length!==want[Number(f)][j])throw Error('minimum');
 if(!f&&j===2){if(B.best.join()!=='7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071')throw Error('bank');
  for(const p of B.best){const O=solve(MASKS.filter(z=>z[0]!==p),ROWS.length,H,150000);if(O&&O.best.length<=14)throw Error('uniqueness');}}
 if(j===1){
  const n=f?8:12;
  if(solve(MASKS,ROWS.length,H,52609).best.length!==n||solve(MASKS,ROWS.length,H,52608)?.best.length===n)throw Error('second cap');
 }
}
```
