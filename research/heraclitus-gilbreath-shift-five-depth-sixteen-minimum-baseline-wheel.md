# The span-200 shift-five word: sharp composite guards above the 23-wheel

Take [Littlewood's unique minimum-cap ordinary-gap-16 word](https://github.com/eliottcassidy2000/math/blob/8fdcd941d36d2b0592163b7cee262b87a1f00c98/research/littlewood-gilbreath-row-zero-cold-shift-five-depth-sixteen.md), whose columns 0 and 5 are binary at depths 0–15 and first hit 2 at depth 16. Its 23 marked prime offsets are 0, 2, 6, 12, 18, 30, 32, 36, 42, 50, 60, 72, 86, 102, 116, 128, 140, 146, 156, 168, 182, 198, 200. A prime-tuple admissible progression of starts need not guarantee consecutive primes; the even interloper offsets must all receive proper composite divisors.

**Exact guard result among extensions of the wheel through 23.** The base modulus is 223092870. Among its 60 admissible classes, the only class that can be completed with as few as eight *additional* primes is **179885801**. Seven additional primes never suffice. The eight smallest primes above 23 already suffice, so the minimum extension modulus is exactly **1922760350154212639070**. There are **18** residue classes at that modulus; the smallest positive representative is **45809360373111481241**. This result does not claim minimality among wheels that omit primes from the prescribed baseline.

The smallest representative uses residues (9,23,15,25,29,26,24,8) at (29,31,37,41,43,47,53,59), respectively. Together with the baseline it supplies a fixed divisor at every interloper without covering any marked offset. Once the start exceeds the guard primes all those divisors are proper. The marked linear forms on every such class are again admissible: at the chosen primes none of them is hit, and at every other prime the nonzero progression modulus permutes the residues. Infinitely many genuine realizations in each class would follow from the [prime-tuple conjecture](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf#page=4).

## Why the eight-guard lower bound is exhaustive

For each of the 60 baseline residues keep only the unguarded even offsets. For every prime above 23 and at most 200, enumerate the subsets of those offsets that one allowed start residue covers. Every higher prime can cover at most one offset, because the span is only 200; supply all singleton masks as a relaxation. In the relaxation even allow the same prime to be used at multiple different residues. The exact set-cover dynamic program against this easier problem gives a minimum of 8, with multiplicities 1,8,20,28,3 for minima 8,9,10,11,12. Hence all genuine guard systems need at least eight additions, and exactly one baseline residue can possibly support eight. At the minimum modulus check all actual residue choices at the eight selected primes, enforcing the common CRT start. The relaxed lower bound and genuine upper witness agree.

## Actual-prime finite check

Independent of the composite-guard requirement, I checked the actual required prime sites up to **10^16**, allowing any interloper. The wheel through 41 produces 2613600 residue classes; through 523, 386 large values survive. No full tuple survives the exact strong base-two compositeness test. The primes up to 523 as possible starts are checked separately by trial division. This independently checks Riemann’s [exclusion through 10^16](https://github.com/eliottcassidy2000/math/blob/1c713a57303f139ef5478fb304a4d9d257654c67/research/riemann-gilbreath-shift-five-depth-sixteen-prime-exclusion.md) with a different final sieve cutoff. This is for the unique cap-16 word only; it neither excludes larger caps nor proves an all-depth cutoff.

## Replay

```js
const W=[1,2,3,3,6,1,2,3,4,5,6,7,8,7,6,6,3,5,6,7,8,1],O=[0],ps=[];
for(const h of W)O.push(O.at(-1)+2*h);
for(let n=2;n<=523;n++)if(!ps.some(p=>p*p<=n&&n%p===0))ps.push(n);
const J=[];for(let j=2;j<200;j+=2)if(!O.includes(j))J.push(j);
const R=ps.map(p=>[p,Array.from({length:p},(_,a)=>a).filter(a=>O.every(o=>(o+a)%p!==0))]);
function crt(r,M,p,a){for(;r%BigInt(p)!==BigInt(a);)r+=M;return r;}
let Q=[0n],M=1n;
for(const [p,A]of R){if(p>23)break;Q=Q.flatMap(r=>A.map(a=>crt(r,M,p,a)));M*=BigInt(p);}
const hist={},low=[];
function masks(J,p,A){return A.map(a=>[a,J.reduce((m,j,i)=>m|(((a+j)%p===0?1:0)<<i),0)]).filter(z=>z[1]);}
for(const r of Q){
 const J0=J.filter(j=>ps.filter(p=>p<=23).every(p=>(r+BigInt(j))%BigInt(p)!==0n));
 const ms=new Set(J0.map((_,i)=>1<<i));
 for(const [p,A]of R)if(p>23&&p<=200)for(const [,m]of masks(J0,p,A))ms.add(m);
 const L=[...ms].filter(m=>![...ms].some(k=>k!==m&&(k&m)===m)),F=new Int8Array(1<<J0.length).fill(-1);F[0]=0;
 const I=J0.map((_,i)=>L.filter(k=>(k>>i)&1));
 function cost(s){if(F[s]>=0)return F[s];const j=31-Math.clz32(s&-s);return F[s]=1+Math.min(...I[j].map(k=>cost(s&~k)));}
 const b=cost(F.length-1);hist[b]=(hist[b]??0)+1;
 if(b===8)low.push([r,J0]);if(b<8)throw Error("guard lower");
}
if(low.length!==1||low[0][0]!==179885801n||JSON.stringify(hist)!=='{"8":1,"9":8,"10":20,"11":28,"12":3}')throw Error("baseline classes");
const [r,J0]=low[0],P=R.filter(([p])=>p>23).slice(0,8);
const Min=P.reduce((m,[p])=>m*BigInt(p),M),answers=[];
function complete(i,s,r,m){
 if(i===P.length){if(!s)answers.push(r);return;}
 const [p,A]=P[i];for(const [a,k]of masks(J0,p,A))if(k&s)complete(i+1,s&~k,crt(r,m,p,a),m*BigInt(p));
}
complete(0,(1<<J0.length)-1,r,M);answers.sort((a,b)=>a<b?-1:a>b?1:0);
if(answers.length!==18||answers[0]!==45809360373111481241n||Min!==1922760350154212639070n)throw Error("minimum guard");
function check(O,ps,X){
 const R=ps.map(p=>{const a=new Uint8Array(p).fill(1);for(const j of O)a[(p-j%p)%p]=0;return [p,a];});
 let M=1,F=[0];for(const[p,a]of R){if(p>41)break;const G=[];for(const r of F)for(let j=0;j<p;j++){const w=r+j*M;if(a[w%p])G.push(w);}M*=p;F=G;}
 const P=R.filter(([p])=>p>41),Q=P.map(([p])=>M%p),end=BigInt(O.at(-1));
 const counts=[0,0,0],surv=[];
 const max=Number(X/BigInt(M)), U=new Uint16Array(P.length);
 for(let j=0;j<=max;j++){
   for(let i=0;i<P.length;i++)U[i]=j*Q[i]%P[i][0];
   const base=BigInt(M)*BigInt(j),limit=j===max?Number(X-base-end):M-1;
   const [p0,a0]=P[0], [p1,a1]=P[1], u0=U[0],u1=U[1];
   for(const r of F){
    if(r>limit||(!j&&r<=ps.at(-1)))continue;
    if(!a0[(r+u0)%p0]||!a1[(r+u1)%p1])continue;
    counts[0]++;let ok=true;for(let i=2;i<P.length;i++){const[p,a]=P[i];if(!a[(r+U[i])%p]){ok=false;break;}}if(!ok)continue;
    counts[1]++;const x=base+BigInt(r);
    if(O.every(o=>mr(x+BigInt(o)))){counts[2]++;surv.push(String(x));}
   }
 }
 function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
 const small=[];for(let n=3;n<=ps.at(-1);n+=2)if(O.every(o=>prime(n+o)))small.push(n);
 return {M,F:F.length,counts,surv,small};
}
function mr(n){let d=n-1n,s=0;while(!(d&1n)){s++;d>>=1n;}let a=2n,b=1n;while(d){if(d&1n)b=b*a%n;a=a*a%n;d>>=1n;}if(b===1n||b===n-1n)return true;while(--s>0){b=b*b%n;if(b===n-1n)return true;}return false;}
const finite=check(O,ps,10n**16n);
if(finite.counts.join()!=="25504005,386,0"||finite.small.length||finite.surv.length)throw Error("sieve");
console.log(hist,answers.map(String),finite);
```
