# The repair-coordinate wheel raises the common odd three-loss floor

The upper endpoint of the hypothesized odd three-loss route must exceed **136851294547229309781690**. This is only a branch exclusion. Use the plateau constants and ordered-run cap in the [prior pair-wheel proof](weil-gilbreath-three-loss-joint-pair-wheel-potential-fence.md). In particular there are L=345744867380 gaps, M=L/2 pairs, each gap is 2(1+Ht) with t≥0, every prime factor of H is at least q=345744867421, and the plateau primes are beyond 97. Also use the [prime-13 wheel](gilbreath-three-loss-15015-wheel-prime-13-refinement.md): below the claimed threshold H+2 is divisible by 15015.

## Cumulative excess is itself a residue coordinate

A pair with cost c=t+u≥1 displaces its prime endpoint by 2(2+Hc). If the squarefree wheel W divides H+2, this becomes −4(c−1) modulo W. Thus zero-excess pairs do not change the endpoint state. Let R count the positive-excess pairs and S be their total excess Σ(c−1). Starting at zero, their R+1 partial sums are distinct integer marks in [0,S], and all satisfy x−4s a unit mod W for the same initial x. Every block of W consecutive integers contains exactly φ(W) such marks. Consequently S≥W·floor(R/φ(W)), allowing arbitrary repairs and no assumption of periodicity. The ternary-only version gives the familiar 3/2 rate; a synchronized wheel of five primes has rate 15015/5760, up to the endpoint correction.

If 17 or 19 fails to divide H+2, the ordered cap gives R≥floor(M/18), since the longest run of consecutive minimum pairs is at most p−2≤17. Using W=15015 gives the stated floor at H=q. Otherwise W=4849845 divides H+2. The baseline span 2L+2HM restricts H below q², so H is prime, and the same ordered cap through prime 97 and the stronger synchronized endpoint wheel leave exactly three candidates below the stated target. Small pair wheels that retain the intermediate prime eliminate those three, with finite potentials as in the earlier proof.

## Exact replay

```js
const L=345744867380n,M=L/2n,q=345744867421n,P=15015n,W=4849845n;
const phiP=5760n,phiW=1658880n;
const span=(h,c)=>2n*L+2n*h*c;
const T=span(q,M+P*((M/18n)/phiP));
if(T!==136851294547229309781690n)throw T;
const composite=new Uint8Array(700001),pr=[];
for(let p=2;p<composite.length;p++)if(!composite[p]){
  pr.push(p); for(let j=p*p;j<composite.length;j+=p)composite[j]=1;
}
function prime(n){
 const x=Number(n);
 for(const p of pr){if(p*p>x)return true;if(x%p===0)return false;}
 throw Error("prime bank too short");
}
const cand=[];
for(let h=((q+2n+W-1n)/W)*W-2n;span(h,M)<T;h+=W){
 if(h%2n===0n)continue;
 let j=Infinity;
 for(const p of pr.filter(p=>p>=23&&p<=97)){
  const x=Number((h+2n)%BigInt(p));if(!x)continue;
  let r=1;while(x*r%p!==1)r++;j=Math.min(j,Math.max(r-2,p-1-r));
 }
 if(!Number.isFinite(j))throw Error("all additional primes synchronized");
 const R=M/BigInt(j+1);
 if(span(h,M+W*(R/phiW))<T&&prime(h))cand.push(h);
}
if(String(cand)!=="346797866413,347117956183,348553510303")throw cand;
function certificate(H,w,k){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const ok=Array.from({length:w},(_,x)=>gcd(x,w)===1);
 const U=Array.from({length:w},(_,x)=>x).filter(x=>ok[x]);
 const step=2*Number(H%BigInt(w))%w;
 const E=U.flatMap(x=>{
  const a=[];let seen=false;
  for(let c=0;c<=20;c++){
   if(ok[(x+2+step*c)%w])seen=true;
   const y=(x+4+step*c)%w;
   if(c&&seen&&ok[y])a.push([x,y,10000*c-k]);
  }
  return a;
 });
 const d=new Int32Array(w);
 for(let i=0;i<U.length;i++){
  let changed=false;
  for(const [x,y,s] of E)if(d[y]>d[x]+s){d[y]=d[x]+s;changed=true;}
  if(!changed)break;
 }
 const osc=Math.max(...d)-Math.min(...d);
 if(osc>210000-k||E.some(([x,y,s])=>d[y]>d[x]+s))throw [H,w,k,osc];
 if(span(H,(BigInt(k)*M-BigInt(osc)+9999n)/10000n)<T)throw [H,osc];
}
for(const [i,w,k] of [[0,435,11415],[1,345,11404],[2,345,11357]])certificate(cand[i],w,k);
```

The small pair potentials include all costs up to 20 explicitly; larger costs dominate their entire oscillation. The cumulative-excess bound differs from a phase multiplicity count on compressed input: it does not delete prime labels or alter their original order, and uses only the real pair endpoint constraints already implied by the hypothesized plateau.
