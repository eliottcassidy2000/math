# The widened center cut is attained at every power of four

In the fixed 30-wrap grouped CRT-center model, with 888D distinct products, distance at least 192D, and the 72D mandatory centers excluded, **the cut lower bound is the true minimum on both rails for every D=4^h, h≥0**. Thus the published floor-sum formulas now compute the actual budget on this entire sequence. This does not address other layouts, arbitrary widths, or Collatz descent.

## From the finite certificate to every power

Combine two prior constructions, neither of which on its own covers the whole sequence:

1. [The mask-96 priority inventory construction](https://github.com/eliottcassidy2000/math/blob/3d645c531022052e41affeea50977c6351d403c7/research/collatz-widened-center-cut-sharp-slope-and-new-integer-optima.md) gives a literal finite-width inventory certificate on each rail. The replay below uses that construction, but feeds it bounded *residue representatives* rather than giant powers.
2. [The full inventory increment](https://github.com/eliottcassidy2000/math/blob/b3a6b98a96f973fc65e2566bf237ccb997e59bda/research/collatz-widened-crt-center-growth-exact-slope-and-eventual-period.md) adds T=2,378,376 width units at the exact cut increment 773,187,228. It uses the increment of the complete inventory vector (not only its weighted price). Moving each endpoint by an integer leaves the reduced-denominator type increments equal to their interval-length increments; the code checks the stable endpoint order down to D=1. Thus concatenating quota counts with that increment preserves feasibility and equality at the cut. Additions are counts of distinct products at the destination width, not repeated reads of the same product.

Modulo T the powers of four starting at 16 visit exactly 990 residues, then return to 16. For each visited residue r, run the exact inventory construction at the representative D0=T+r. This yields 990 simultaneous seeds on both rails, all below 2T. Each checked inventory meets the bound, has no remaining quota, and satisfies all 1023 distance cuts. Every genuine width ≥2T is in one of these classes and is reached from its seed by nonnegative repetitions of the full inventory increment. Genuine widths below 2T are checked directly, with [D=1](https://github.com/eliottcassidy2000/math/blob/e2774493139cba2b0779dc82f902864239f55c9b/research/collatz-optimal-distance-192-bank-exact-325-new-centers.md) from the original certificate.

Consequently the phase corrections previously proved for the [lower bounds](https://github.com/eliottcassidy2000/math/blob/6171ec8bb3e1366f950257461335dade84218d4e/research/collatz-widened-center-cut-price-exact-period.md) describe the true grouped optima, with no extra integer-cover penalty at any genuine widening. In particular the rail difference really is 15-periodic starting at h=1.

## Exact replay (Node.js)

The finite width stage uses integer arithmetic for stock, selected counts, and bounds. The small alphabet counts and totient/Möbius divisors are within safe integer range. This replay verifies the residue seeds; the independently certified homogeneous increment is linked above.

```js


const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,y)=>(x%y+y)%y, ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const divs=n=>{let v=[];for(let d=1;d*d<=n;d++)if(n%d===0){v.push(d);if(d*d!==n)v.push(n/d);}return v};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s;};
const P=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n))throw Error("phase");
 if(n===7502)throw Error("cap boundary");if(n>7502)continue;
 P.set(n,[...(P.get(n)??[]),i]);
}
const H=new Map(), W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
for(const [n,L] of P)for(const d of divs(n)) H.set(d,[...(H.get(d)??[]),[n,L]]);
const Q=Z.reduce((u,[a])=>lcm(u,242n*BigInt(a)),1n);
const cmp=([a,b],[c,d])=>a<c?-1:a>c?1:b<d?-1:b>d?1:0;

const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const F=new Map(), base=Array(A.length).fill(0n);
const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),x=h*BigInt(d-b);return [x,x+12n*BigInt(b)*h]});
const E=[...new Set(ep)].sort((a,b)=>a<b?-1:1);
for(let i=0;i+1<E.length;i++){
 const L=E[i],R=E[i+1], I=Z.reduce((s,_,j)=>s|((ep[2*j]<=L&&L<ep[2*j+1])?1<<j:0),0);
 for(const [d,rows] of H){
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(I&(1<<j)),0);if(!a)continue;if(!A.includes(a))throw Error("new mask "+a);v[A.indexOf(a)]++;seed||=n===4752&&a===584;}
  if(v.every(x=>!x))continue;
  const phi=divs(d).reduce((s,e)=>s+mu(d/e)*e,0),c=(R-L)*BigInt(phi);
  if(seed){v.forEach((x,j)=>base[j]+=BigInt(x)*c);continue;}
  const k=v.join();F.set(k,(F.get(k)??0n)+c);
 }
}
const cost=v=>v.reduce((s,x,j)=>s+x*(W.get(A[j])??0),0), opts=[];
const pos=base.slice();
for(const [k,n] of F){const v=k.split(',').map(Number),w=cost(v);
 if(w>4)v.forEach((x,j)=>pos[j]+=BigInt(x)*n);
 if(w===4)opts.push([v,n]);
}
const U=182n*Q;
const x91=X.map((x,j)=>91*x+15*([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
const dot=(a,b)=>{let x=a&b,t=0;for(;x;x&=x-1)t^=1;return t};
for(const [xs,d] of [[X,192],[x91,192*91]])if(xs.reduce((a,b)=>a+b)!==d*37/8||Array.from({length:1023},(_,i)=>xs.reduce((s,x,j)=>s+x*dot(A[j],i+1),0)).some(z=>z<d))throw Error("read code");
const tgt=x91.map(x=>BigInt(x)*U/91n),cap=pos.map(n=>182n*n);
const need=a=>{const j=A.indexOf(a);return tgt[j]-cap[j]};
const rem=new Map();
for(const a of [48,72,3,5,386,208])rem.set(a+',1',need(a));
rem.set("36,1:260,1",need(260));rem.set("36,2",(need(36)-need(260))/2n);rem.set("768,2",need(768)/2n);
if(need(9)!==0n||[...rem.values()].some(x=>x<0n))throw Error("priced demand");
const priced=v=>v.flatMap((x,j)=>W.has(A[j])&&x?[[A[j],x]]:[]).join(':');
let chosen=0n;
for(const [k,n] of F)if(cost(k.split(',').map(Number))>4)chosen+=182n*n;
for(const [v,n] of [...opts].sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)])){
 const k=priced(v),r=rem.get(k);if(r===undefined)throw Error("new shape");
 const take=r<182n*n?r:182n*n;rem.set(k,r-take);chosen+=take;
 v.forEach((x,j)=>cap[j]+=BigInt(x)*take);
}
if([...rem.values()].some(Boolean)||cap.some((n,j)=>n<tgt[j]))throw Error("infeasible");
if(chosen*2002n!==650831n*U)throw Error("not tight "+Number(chosen)/Number(U));
const total=base.slice();for(const [k,n] of F)k.split(',').map(Number).forEach((x,j)=>total[j]+=BigInt(x)*n);
if(total.some((n,j)=>A[j]!==584&&182n*n<=tgt[j]))throw Error("no reserve");

const dist0=Array.from({length:1024},(_,v)=>X.reduce((q,x,j)=>q+x*dot(A[j],v),0));
function finite(D,neg){
const s=neg?-1n:1n,M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
const ep=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),x=h*(D*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b))+s*BigInt(b));return [x,x+D*12n*BigInt(b)*h]});
const E=[...new Set(ep)].sort((a,b)=>a<b?-1:1),F=new Map(),base=A.map(()=>0n);
for(let i=0;i+1<E.length;i++){
 const L=E[i],R=E[i+1], I=Z.reduce((s,_,j)=>s|((ep[2*j]<=L&&L<ep[2*j+1])?1<<j:0),0);
 for(const [d,rows] of H){
  const c=divs(d).reduce((s,e)=>s+BigInt(mu(d/e))*(ceil(R*BigInt(e),Q)-ceil(L*BigInt(e),Q)),0n);if(!c)continue;
  const v=A.map(()=>0);let seed=false;
  for(const [n,J] of rows){const a=J.reduce((s,j)=>s|(I&(1<<j)),0);if(!a)continue;if(!A.includes(a))throw Error("new mask "+a);v[A.indexOf(a)]++;seed||=n===4752&&a===584;}
  if(v.every(x=>!x))continue;
  if(seed){v.forEach((x,j)=>base[j]+=BigInt(x)*c);continue;}
  const k=v.join();F.set(k,(F.get(k)??0n)+c);
 }
}
const cap=base.slice(),opts=[];
let S=base.reduce((s,x,j)=>s+x*BigInt(W.get(A[j])??0),0n),B=0n,chosen=0n;
for(const [k,n] of F){const v=k.split(',').map(Number),w=cost(v);
 if(w>4){v.forEach((x,j)=>cap[j]+=BigInt(x)*n);chosen+=n;B+=BigInt(w-4)*n;}
 if(w===4)opts.push([v,n]);
}
const delta=34n*D-cap[A.indexOf(9)];
const tgt=X.map((x,j)=>BigInt(x)*D+delta*BigInt([5,8,257].includes(A[j])?1:[1,9,260].includes(A[j])?-1:0));
if(tgt.reduce((a,b)=>a+b)!==888n*D||tgt.some(x=>x<0n))throw Error('length');
for(let i=1;i<1024;i++){
 const adj=dot(5,i)+dot(8,i)+dot(257,i)-dot(1,i)-dot(9,i)-dot(260,i);
 if(BigInt(dist0[i])*D+BigInt(adj)*delta<192n*D)throw Error('distance');
}
if(base[A.indexOf(584)]!==72n*D)throw Error('anchors');
const demand=a=>tgt[A.indexOf(a)]-cap[A.indexOf(a)];
const rem=new Map();
for(const a of [48,72,3,5,386,208])rem.set(a+',1',demand(a));
rem.set("36,1:260,1",demand(260));rem.set("36,2",ceil(demand(36)-demand(260),2n));rem.set("768,2",ceil(demand(768),2n));
for(const [v,n] of opts.sort((a,b)=>b[0][A.indexOf(96)]-a[0][A.indexOf(96)]||b[0][A.indexOf(530)]-a[0][A.indexOf(530)])){
 const k=priced(v),r=rem.get(k);if(r===undefined||r<0n)throw Error("need");
 const take=r<n?r:n;rem.set(k,r-take);chosen+=take;
 v.forEach((x,j)=>cap[j]+=BigInt(x)*take);
}
const deficit=A.map((a,j)=>[a,Number(tgt[j]-cap[j])]).filter(([a,x])=>x>0);
return {D:Number(D),neg,delta:Number(delta),chosen,lower:ceil(1872n*D-S-B,4n),deficit,rem:[...rem.values()].map(Number)};
}

const T=2378376n, inc=773187228n, residues=new Set();
for(let r=16n;!residues.has(r);r=4n*r%T)residues.add(r);
if(residues.size!==990)throw Error("orbit");
for(const neg of [false,true]){
 const s=neg?-1n:1n, M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
 const lines=Z.flatMap(([a,b,d])=>{const h=Q/(242n*BigInt(a)),c=h*s*BigInt(b);
 const L=h*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b));return [[L,c],[L+12n*BigInt(b)*h,c]]}).sort(cmp);
 for(let i=0;i<lines.length;i++){
  const [a,b]=lines[i];
  if(a*T%Q!==0n||i&&lines[i-1][0]+lines[i-1][1]>a+b)throw Error('affine order');
 }
}
if(inc*2002n!==650831n*T)throw Error('block price shift');

const check=(D)=>{for(const neg of [false,true]){
 const v=finite(D,neg);
 if(v.chosen!==v.lower||v.deficit.length||v.rem.some(Boolean))throw Error("not tight "+D+" "+neg+" "+JSON.stringify(v.deficit));
}};
for(let h=1;4n**BigInt(h)<2n*T;h++)check(4n**BigInt(h));
let k=0;
for(const r of residues){check(T+r);if(++k%100===0)console.log(k);}
console.log("All 990 orbit seeds and all powers below 2T checked.");

```
