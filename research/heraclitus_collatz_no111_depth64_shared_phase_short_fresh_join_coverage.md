# Collatz: the short fresh-join coverage of depth-64 no-111 survivors

Extend the [one-pattern 100 test](https://github.com/eliottcassidy2000/math/blob/98e68457db62dc112dd11466d466cac5431da12b/research/fermat-collatz-no-111-100-smaller-join-whole-classes.md) using the [shared ternary and integer compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md). Use the positive shortcut and require a **positive-time** landing i≤H, before any strict drop, and a smaller positive ancestor via a different incoming edge. This is a certificate for the smaller-seed induction, not for a square-sum constraint. The depth is a forward horizon, not a lower bound on a counterexample.

At H=64 there are 74,130 dyadic classes whose first 64 parities contain no 111 and whose every positive lift has no strict drop through that horizon. With arbitrary one-step fresh ancestors, 29,351 entire classes are certified, up from the 29,348 certified by 100 alone. Reverse lengths two and three add no entire classes; length four adds exactly 60, and lengths five through seven add none. Thus **29,411 entire classes** are certified with up to seven inverse steps, leaving **44,719** whose whole class is not covered. Counting the conditional ternary witnesses on the same seed raises the coverage to **76,395,987 of 162,122,310** joint classes (47.1224%). Every surviving dyadic word has *some* eligible ternary lifts, but not every lift. This is exact eventual coverage, with all its promised positive-time certificates valid already for seeds ≥3 in the covered classes; finitely many additional small-seed witnesses are not counted.

## Shared address and exact quantifiers

A forward prefix of length i has y=(3^t n+C)/2^i, and a candidate reverse word of length k and odd count s has root
```
u = (2^k 3^t n + B)/(2^i 3^s),      B=2^k C − 2^i C_reverse.
```
The last bit of the reverse word is opposite the forward incoming bit. Since the affine parity encoding has an odd numerator multiplier, an integral positive solved root realizes that parity word. At a prefix mark, divisibility by 2^i is already guaranteed. If s≤t, the remaining integrality check is independent of the lift; if s>t, require 3^t|B and solve one congruence for n modulo 3^(s−t). This uses the actual same n, not a new seed per landing.

The reverse slope must be less than one for arbitrarily large lifts, or equal to one with negative intercept relative to n. For each such word solve both u≥1 and u<n exactly with integer floor and ceiling. They give a lower threshold on n. For an integral whole-cylinder witness, carry the smallest such threshold per read budget along the forward branches; apply it at the least positive lift of the completed dyadic word, not prematurely at the least lift of an earlier prefix. For a conditional witness, carry the actual n mod 3^7 mask and the largest lower threshold among the words used. Conditional words need s>t, so these masks update only in shallow prefixes; the maximum conditional threshold anywhere in the census is 3. All reached unconditional cylinders at reverse budget seven have a witness valid at their least positive lift. The component of 1 is not classified by this census; uncovered addresses are simply not certified by this bounded method.

A separate direct reverse-tree replay at depth 12 visits actual integers at sufficiently large representatives and recovers the 540 supported joint classes without using the symbolic carry code. The larger replay tracks only allowed no-111 words, not all 2^64 forward addresses.

## Replay

```js
function census(N,R){
 const p=[1n],q=[1n];for(let i=1;i<=N+R+2;i++){p.push(p.at(-1)*3n);q.push(q.at(-1)*2n);}
 const mod=(a,b)=>(a%b+b)%b;
 // Mathematical floor for the signed intercept.
 const floor=(a,b)=>(a-mod(a,b))/b;
 let W=[[0n,0,0]], bank=Array.from({length:2},()=>Array.from({length:R+1},()=>new Map()));
 const B=bank, cond=[]; const L=Number(p[R]); const masks=new Map();function cls(s,r){const key=s+','+r;if(masks.has(key))return masks.get(key);let z=0n;for(let j=Number(r);j<L;j+=Number(p[s]))z|=1n<<BigInt(j);masks.set(key,z);return z;} const ALL=(1n<<BigInt(L))-1n;
 for(let k=1;k<=R;k++){
  const V=[];
  for(const [c,s] of W)for(let b=0;b<2;b++){
   const C=b?3n*c+q[k-1]:c,S=s+b;V.push([C,S,b]);if(!S)continue;cond.push([k,C,S,b]);
   let a=mod(C,p[S]);for(let j=0;j<k;j++)a=(a+(a&1n)*p[S])/2n; // divide by 2 modulo odd p[S]
   const bag=B[b][S].get(a)||[];bag.push([k,C]);B[b][S].set(a,bag);
  }W=V;
 }
 let A=[{x:0n,c:0n,t:0,r:0,limits:Array(R+1).fill(null), mask:0n, cap:1n}],out=[];
 for(let i=1;i<=N;i++){
  const V=[];
  for(const {x,c,t,r,limits,mask,cap} of A)for(let b=0;b<2;b++){
   if(b&&r===2)continue;
   const T=t+b;if(p[T]<=q[i])continue;
   const y=(p[t]*x+c)/q[i-1],X=x+q[i-1]*((y&1n)^BigInt(b)),C=b?3n*c+q[i-1]:c,Y=(p[T]*X+C)/q[i];
   const next=limits.slice();
   if(next[1]!==1n)for(let s=1;s<=Math.min(R,T);s++)for(const [k,v] of B[b^1][s].get(mod(Y,p[s]))??[]){
    if(next[k]===1n)continue;
    const d=q[i]*p[s],a=q[k]*p[T],f=q[k]*C-q[i]*v;
    if(a>d||a===d&&f>=0n)continue;
    let h=floor(d-f+a-1n,a); // ceil((d-f)/a)
    if(h<1n)h=1n;
    if(a<d){const r=floor(f,d-a)+1n;if(r>h)h=r;}
    if(next[k]===null||next[k]>h)next[k]=h;
   }
   
   let m=mask, H=cap;
   if(m!==ALL&&T<R)for(const [k,v,s,last] of cond){
    if(last===b||s<=T)continue;
    const den=q[i]*p[s],a=q[k]*p[T],f=q[k]*C-q[i]*v;
    if(a>den||a===den&&f>=0n||f%p[T])continue;
    let r=mod(-f/p[T],p[s-T]);for(let j=0;j<k;j++)r=(r+(r&1n)*p[s-T])/2n;
    let h=floor(den-f+a-1n,a);if(a<den){const r=floor(f,den-a)+1n;if(r>h)h=r;}
    m|=cls(s-T,r);if(h>H)H=h;
   }
   V.push({x:X,c:C,t:T,r:b?r+1:0,limits:next,mask:m,cap:H});
  }
  A=V;
  if([12,27,30,40,50,64].includes(i)){
   let exact=Array(R+1).fill(0),event=exact.slice();for(const a of A){let g=false,h=false;for(let k=1;k<=R;k++){const u=a.limits[k];if(u!==null){h=true;if(u<=a.x)g=true;}if(g)exact[k]++;if(h)event[k]++;}}
   
   let any=0,whole=0,strict=0,uncertain=0,ph=0n,leastCap=0n;const weights=new Map();
   for(const a of A){const un=a.limits.some(x=>x!==null);if(a.mask||un)any++;
    if(un||a.mask===ALL){whole++;if((un&&a.limits.some(t=>t!==null&&t<=a.x))||a.mask===ALL&&a.cap<=a.x)strict++;else uncertain++;}
    if(a.cap>leastCap)leastCap=a.cap;
    const mask=un?ALL:a.mask;let count=weights.get(mask);if(count===undefined){count=0n;for(let u=mask;u;u&=u-1n)count++;weights.set(mask,count);}ph+=count;
   }
   out.push([i,A.length,exact.slice(1),event.slice(1),{any,whole,strict,uncertain,ph:String(ph),phD:String(BigInt(L)*BigInt(A.length)),maxCap:String(leastCap)}]);
  }
 }
 return out;
}

function directCheck(H,R){
 const L=1n<<BigInt(H),U=3n**BigInt(R),T=x=>x&1n?(3n*x+1n)/2n:x/2n;
 let c=0;for(let row=1n;row<L;row+=2n){
   let x=row,a=[row],t=0;
   for(let i=1;i<=H;i++){if(x&1n)t++;x=T(x);a.push(x);if(i>=3&&a[i-1]%2n&&a[i-2]%2n&&a[i-3]%2n||3n**BigInt(t)<=1n<<BigInt(i))break;}
   if(a.length<=H||a.slice(0,-1).some((x,i,A)=>i>=2&&x%2n&&A[i-1]%2n&&A[i-2]%2n))continue;
   // Filter the last coefficient separately in case the loop broke at the final step.
   if(3n**BigInt(t)<=L)continue;
   for(let z=0n;z<U;z++){
    const n=row+L*(z+U*10n**18n);let y=n,ok=false;
    function inv(q,k){if(q<n)return true;if(!k)return false;
     return inv(2n*q,k-1)||q%3n===2n&&inv((2n*q-1n)/3n,k-1);}
    for(let i=1;i<=H&&!ok;i++){
     const prev=y;y=T(y);
     if(prev%2n)ok=inv(2n*y,R-1);
     else if(y%3n===2n)ok=inv((2n*y-1n)/3n,R-1);
    }
    if(ok)c++;
   }
 }
 return c;
}
if(directCheck(12,7)!==540)throw Error("independent reverse replay");
const result=census(64,7);
const a=result.at(-1);if(a[1]!==74130||a[2].join(',')!=="29351,29351,29351,29411,29411,29411,29411"||a[4].ph!=="76395987"||a[4].whole!==29411||a[4].strict!==29411||a[4].maxCap!=="3")throw Error('census');
console.log(result);
```
