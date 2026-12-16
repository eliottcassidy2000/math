# All 25 skipped-level wheel minima through one million are exact

At every width-eight multiplicative tiling prime 17<p<1,000,000, the least number of full continuations over **all prefix ratios** is (p−1)/8−1. The [eighth-power-transversal census](https://github.com/eliottcassidy2000/math/blob/ff5e264e68539c95c262ad8d45e636e9f04db7c4/research/gilbreath-all-ratio-eighth-power-wheel-minima-million-screen.md) covers 164 of these primes. This note covers the other **25**, which have nonconsecutive or shifted dyadic splitting levels. It extends the [four skipped-level benchmarks](https://github.com/eliottcassidy2000/abstract-structures/blob/ea31504df019a9999f9414d8d07b65e14605850a/concepts/guarded-computation/gilbreath-skipped-dyadic-wheel-exact-minima-and-pascal-decoder.md).

At the smaller counting bound (p−1)/8−2, every new tile must partition the nonzero complement of the 16 nonzero prefix cells. The three active dyadic characters must vanish on that prefix. Scan every physical ratio mod p after normalizing K to one; if K=0, all continuations coincide, which cannot fill these wheels. Exactly 299 ratios pass the dyadic balance tests, with 175 killed by a character into the wheel field and 94 more by auxiliary fields. The final 30 all belong to **p=761,297** (active levels 1,3,4), with required binary step weight 95,160. Their lightest lift has weight **378,874**, at ratio **448,381**, so none is a cover. Dropping one tile already within the prefix from the full dyadic tiling gives the upper bound at every wheel, including this one. All physical first-hit constraints and neutralization are as in the prior skipped-level result.

## Singular quotient and one inverse for the last wheel

Take H=1+X^(p−1) and let F be the eight-step polynomial in multiplicative logs. At p=761,297, the exact gcd is G=(X+1)^13, certified by an inverse of F/G mod H/G. Independently, the order of 2 mod the odd prime 47,581 is 47,580, and the eight log exponents are distinct modulo 47,581. The only nontrivial odd-order irreducible factor therefore cannot divide this sparse polynomial. The repeated-root thickness at 1 is 13.

Rather than multiply dense binary polynomials for each ratio, divide a sparse prefix difference by G=(1+X^16)/(1+X)^3. A marked monomial X^e gives four runs, one from each of e,e+1,e+2,e+3, stepping by 16 and truncated below p−1. Terms above the truncation cancel in the quotient of the complete prefix difference. Multiplying the precomputed inverse by each run takes a logarithmic number of cyclic shifts and XORs by repeated doubling. Add a full step tiling to the result and verify the original convolution at all positions. The kernel is period-16 corrections divisible on one period by (X+1)^3; the weighted Pascal fold minimizes the support over this exact space. This combines the [run inverse](https://github.com/eliottcassidy2000/math/blob/589d36c727eed3b4e8adc7c1c53093b082e5147b/research/gilbreath-all-ratio-million-screen-closed-binary-run-inverse.md) and the repeated-root fold without making the correction period squarefree.

## Replay

```js
function scan(N,from=1000000){
const comp=new Uint8Array(N+1);for(let d=2;d*d<=N;d++)if(!comp[d])for(let k=d*d;k<=N;k+=d)comp[k]=1;
function pw(a,n,p){let r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n=Math.floor(n/2);}return r;}
function van(ex,j){const m=2**j,h=m/2,A=new Map;for(const x of ex){const r=x%m,k=r%h;A.set(k,(A.get(k)||0)+(r<h?1:-1));}return [...A.values()].every(a=>!a);}
let total=0,odd=0,exceptions=[],split={};
const P=[60,58,57,55,54,52,51,49,48,42,36,30,24,18,12,6];
for(let p=1+8*Math.ceil((from-1)/8);p<=N;p+=8){
 if(comp[p])continue;
 let n=p-1,w=1,h=0;while(!(n%2)){n/=2;w*=2;h++;}
 let g=2;while(pw(g,(p-1)/2,p)!==p-1)g++;
 const R=pw(g,n,p),ix=new Map();let t=1;for(let j=0;j<w;j++){ix.set(t,j);t=t*R%p;}
 const E=Array.from({length:8},(_,i)=>ix.get(pw(i+1,n,p)));const L=[];for(let j=1;j<=h;j++)if(van(E,j))L.push(j);
 if(L.length!==3)continue;
 total++;if(L.join(',')!=="1,2,3")exceptions.push([p,L]);
 
}
return {total,exceptions,split};}
function ratios(p,levels){
 let n=p-1,tail=n,H=1;while(!(tail&1)){tail/=2;H*=2;}
 function pw(a,k){let b=1;while(k){if(k%2)b=b*a%p;a=a*a%p;k=Math.floor(k/2);}return b;}
 let g=2;while(pw(g,n/2)===1)g++;
 const T=pw(g,tail),M=new Map;for(let i=0,v=1;i<H;i++,v=v*T%p)M.set(v,i);
 const log=new Uint16Array(p);for(let x=1;x<p;x++)log[x]=M.get(pw(x,tail));
 const basis=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5], seen=new Int32Array(p),vals=new Uint16Array(16), out=[];
 const banks=levels.map(j=>new Int8Array(2**(j-1)));
 cLoop: for(let c=0;c<p;c++){
  for(let i=0;i<16;i++){const v=((16-i)*c+basis[i])%p;if(!v||seen[v]===c+1)continue cLoop;seen[v]=c+1;vals[i]=log[v];}
  for(let j=0;j<levels.length;j++){const B=banks[j], h=B.length;B.fill(0);for(const x of vals)B[x&(h-1)]+=x&h?-1:1;if(B.some(x=>x))continue cLoop;}
  out.push(c);
 }
 return [p,levels,out];
}
function screen(p,levels,cs){
 function pow(a,k,q=p){let b=1;while(k){if(k%2)b=b*a%q;a=a*a%q;k=Math.floor(k/2);}return b;}
 let n=p-1,F=[];for(let q=2;q*q<=n;q++)if(n%q===0){F.push(q);while(n%q===0)n/=q;}if(n>1)F.push(n);
 let g=2;while(F.some(q=>pow(g,(p-1)/q)===1))g++;
 const L=new Int32Array(p);for(let i=0,v=1;i<p-1;i++,v=v*g%p)L[v]=i;
 const ex=Array.from({length:8},(_,i)=>L[i+1]), P=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5];
 let h=1;while((p-1)%(2*h)===0)h*=2;
 function test(E,k){let z=0;for(const e of E)z^=((e&k)===k?1:0);return z;}
 let v=0;while(v<h&&!test(ex,v))v++;
 let sol=[], parity=[];
 for(const c of cs){const offsets=P.map((q,j)=>(p-(((16-j)*c+q)%p))%p), E=offsets.map(j=>L[j]);
 let ok=true;for(let k=0;k<v;k++)if(test(E,k) !== +((k&h-1)===h-1&&(((p-1)/h)&1))){ok=false;break;}
 if(ok)sol.push([c,offsets]);else parity.push(c);
 }
 const field=[],live=sol.slice(),base=Array.from({length:8},()=>1);
 for(let k=1;k<p-1&&live.length;k++){
  let sm=0;for(let j=0;j<8;j++){base[j]=base[j]*(j+1)%p;sm+=base[j];}
  if(sm%p)continue;
  for(let j=live.length-1;j>=0;j--){const [c,O]=live[j];let B=0;for(const a of O)B=(B+pow(a,k))%p;if(B){field.push([c,k,B,g]);live.splice(j,1);}}
 }
 return {p,levels,v,parity,field,live:live.map(x=>x[0]),g};
}
function aux(p,g,cs){
 const N=p-1;
 function prime(q){for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>1;}
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 function pw(a,k,q){let b=1;while(k){if(k%2)b=b*a%q;a=a*a%q;k=Math.floor(k/2);}return b;}
 const L=new Int32Array(p);for(let i=0,v=1;i<N;i++,v=v*g%p)L[v]=i;
 const P=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5], ex=Array.from({length:8},(_,i)=>L[i+1]);
 let R=cs.map(c=>[c,P.map((a,i)=>L[(p-(((16-i)*c+a)%p))%p])]),out=[];
 for(let q=2;q<=80000&&R.length;q++)if(prime(q)){
  let d=gcd(q-1,N);if(d<16&&q>2000)continue;
  let n=d,F=[];for(let j=2;j*j<=n;j++)if(n%j===0){F.push(j);while(n%j===0)n/=j;}if(n>1)F.push(n);
  let b=2,w=pw(b,(q-1)/d,q);while(F.some(l=>pw(w,d/l,q)===1))w=pw(++b,(q-1)/d,q);
  const A=ex.map(e=>pw(w,e%d,q)),B=ex.map(()=>1);
  for(let k=1,z=w;k<d&&R.length;k++,z=z*w%q){
   let sm=0;for(let i=0;i<8;i++){B[i]=B[i]*A[i]%q;sm+=B[i];}if(sm%q)continue;
   for(let j=R.length-1;j>=0;j--){let s=0;for(const e of R[j][1])s=(s+pw(z,e%d,q))%q;if(s){out.push([R[j][0],q,z,s]);R.splice(j,1);}}
  }
 }
 return {p,g,cert:out,live:R.map(a=>a[0])};
}
function close(p,cs){
const N=p-1,k=13,T=16,bit=i=>1n<<BigInt(i),H=bit(N)|1n,all=bit(N)-1n;
const L=new Int32Array(p);for(let i=0,x=1;i<N;i++,x=x*3%p)L[x]=i;
const ex=Array.from({length:8},(_,j)=>L[j+1]),F=ex.reduce((s,v)=>s^bit(v),0n);
function quo(f){let s=f^(f<<1n)^(f<<2n)^(f<<3n);for(let t=16;t<N+16;t*=2)s=(s^(s<<BigInt(t)))&all;return s;}
let h=quo(H),u=quo(F),v=h;
function timesG(w){let z=0n;for(let j=0;j<=13;j++)if((j&13)===j)z^=w<<BigInt(j);return z;}
if(timesG(h)!==H||timesG(u)!==F)throw Error("quotient");
let du=u.toString(2).length-1,dv=N-k,s=1n,j=0n,rounds=0;
function step(u,w,d){while(u&&!(u&1n)){if(w&1n)w^=h;u>>=1n;w>>=1n;d--;}return [u,w,d];}
while(u!==1n&&v!==1n&&u&&v){
 [u,s,du]=step(u,s,du);[v,j,dv]=step(v,j,dv);
 if(u===1n||v===1n)break;
 if(du<dv){[du,dv]=[dv,du];[u,v]=[v,u];[s,j]=[j,s];}
 u^=v;s^=j;while(u&&!(u>>BigInt(du)))du--;rounds++;
}
if(u!==1n&&v!==1n)return {gcdLarger:true,du,dv,rounds};
const inv=u===1n?s:j;
const rot=(w,a)=>{a%=N;return !a?w:((w<<BigInt(a))&all)|(w>>BigInt(N-a));};
function run(w,z){let O=0n,j=0,d=16;for(;z;z=Math.floor(z/2),d*=2){if(z%2){O^=rot(w,j);j+=d;}w^=rot(w,d);}return O;}
let full=0n; // nonsplitting digit positions are bit 1 and all lifts of the 16 quotient
for(let z=0;z<N;z+=16)full|=bit(z)|bit(z+2);
const fill=w=>ex.reduce((a,e)=>a^rot(w,e),0n);
if(fill(full)!==all)throw Error("tiling");
const R=[],P=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5];
function weights(a,b,e){
 if(e===0)return a.reduce((s,v,i)=>s+Math.min(v,b[i]),0);
 const n=a.length,h=n/2;
 if(e>=h)return weights(a.slice(0,h).map((v,i)=>v+a[i+h]),b.slice(0,h).map((v,i)=>v+b[i+h]),e-h);
 return weights(a.slice(0,h).map((v,i)=>Math.min(v+a[i+h],b[i]+b[i+h])),a.slice(0,h).map((v,i)=>Math.min(v+b[i+h],b[i]+a[i+h])),e);
}
for(const c of cs){
 let missing=0n;let Z=full;
 for(let i=0;i<16;i++){
  const e=L[(p-(((16-i)*c+P[i])%p))%p];missing^=bit(e);
  for(let a=e;a<Math.min(N,e+4);a++)Z^=rot(run(inv,Math.ceil((N-a)/16)),a);
 }
 if(timesG(quo(missing))!==missing||fill(Z)!==(all^missing))throw Error("replay "+c);
 const W=Array(T).fill(0),X=Z.toString(16);
 for(let i=0;i<X.length;i++){let o=parseInt(X[X.length-i-1],16);for(let j=0;j<4;j++)W[(4*i+j)%16]+=(o>>j)&1;}
 R.push([c,weights(W,W.map(w=>N/T-w),T-k)]);
}
return {rounds,R};
}
const primes=scan(1000000,25).exceptions;
const ds=primes.map(([p,lv])=>ratios(p,lv));
if(ds.length!==25||ds.reduce((a,b)=>a+b[2].length,0)!==299)throw Error("dyadic census");
const f=ds.map(x=>screen(...x));
if(f.reduce((a,b)=>a+b.field.length,0)!==175||f.some(x=>x.parity.length))throw Error("field census");
const a=f.filter(x=>x.live.length).map(x=>aux(x.p,x.g,x.live));
if(a.reduce((s,v)=>s+v.cert.length,0)!==94)throw Error("aux census");
const left=a.filter(x=>x.live.length);
if(left.length!==1||left[0].p!==761297||left[0].live.length!==30)throw Error("residual");
const z=close(left[0].p,left[0].live);
if(z.rounds!==442975||z.R.length!==30||Math.min(...z.R.map(x=>x[1]))!==378874)throw Error("binary certificate");
console.log("all",z);
```

The census concerns synthetic modular wheel covers and does not establish consecutive prime realizations or Gilbreath's conjecture.
