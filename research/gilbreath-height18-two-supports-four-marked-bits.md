# Two named start sets, or four marked bits, distinguish the height-18 drift

[Euler’s 14-prime/adaptive verifier](https://github.com/eliottcassidy2000/math/blob/5255ce6775178d87497d72e48f58173f3e1c5cb7/research/gilbreath-height18-prime-menu-exact-adaptive-fault-budget.md) reports only whether a prime has any permitted start. Keep the named starts instead. For 908196 signed drifts in the same bounded smooth bank, two full reports at primes **3307 and 3313** distinguish the winner, and no one full report at any prime through 4096 suffices. The two full reports should not be costed as two ordinary pass/fail probes. A cheaper replacement uses just **four particular membership bits**: (3917,812), (3917,2597), (3923,24), (3923,818). Each pair labels a prime and a named normalized start. All four answers for the winner are yes, and no rival has that transcript. No minimum for individual membership bits is asserted.

For a nonzero residue D write S_p(D) for the set of x such that every x+r(r−8)+8D(r−2s_r) is a nonzero nonsquare, using s=(0,1,2,3,3), r=0,...,4. Use D=6/h or −6/h depending on mask 23 or 232. This is a *marked* report (phase-zero discriminant subtracted and start labeled in that chart), rather than its cardinality or a translation orbit. At each of 3307,3313 the target support identifies its D uniquely among nonzero residues. It leaves 276 and 280 signed candidates respectively, with exactly one in common. Conversely for each p from 7 to 4096, at least 209 signed candidates already share the target's exact D, so any coarser read of that residue, including the full marked support, cannot distinguish it. At 2,3,5 the report is determined by the mask alone: those primes divide both the drift and block sum. Mod 2 and 3 only 0 appears; at 5 the offsets for each mask cover [0,1,3,4] for mask 23 and [0,1,2,4] for mask 232. Neither distinguishing power nor its failure is assumed here: in either case p=5 depends on the mask alone, and multiple candidates share the winner's mask. These claims are finite uniqueness tests, not a method to find an actual prime run.

## Replay
Use U,V,Z,H from the [least-drift proof](https://github.com/eliottcassidy2000/math/blob/83e4bcd4197e318407038fefe14c54724bdce2ee/research/gilbreath-minimal-smooth-drift-at-height-18.md). The distinct exponent triples can be packed in three octets. Comparing D is an exact lower bound on what a single support report can distinguish.
```js
const E=[];
for(let a=1;a<U.length;a++)for(let b=1;b<V.length&&U[a]*V[b]*5n<=H;b++)
 for(let c=1;c<Z.length&&U[a]*V[b]*Z[c]<=H;c++)E.push(a<<16|b<<8|c);
const win=-(8<<16|93<<8|27), primes=[],M=4096,C=new Uint8Array(M+1);
for(let p=2;p<=M;p++)if(!C[p]){
 for(let j=p*p;j<=M;j+=p)C[j]=1;
 if(p>=7)primes.push(p);
}
function chart(p){
 const Q=new Uint8Array(p).fill(1);
 for(let x=0;x<p;x++)Q[x*x%p]=0;
 const pow=(x,n)=>{let y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;};
 const K=[2,3,5].map((x,j)=>{
  const R=[1],v=pow(x,p-2);
  for(let n=1;n<[U,V,Z][j].length;n++)R.push(R.at(-1)*v%p);
  return R;
 });
 const D=k=>6*K[0][k>>16]*K[1][k>>8&255]%p*K[2][k&255]%p;
 const d=p-D(-win);
 const support=(x,t)=>[0,1,2,3,3].every((s,r)=>
  Q[((x+r*(r-8)+8*t*(r-2*s))%p+p)%p]);
 return {p,D,d,support};
}
let min=Infinity;
for(const p of primes){
 const {D,d}=chart(p);let n=0;
 for(const k of E){const x=D(k);n+=+(x===d||p-x===d);}
 min=Math.min(min,n);
}
if(min!==209)throw Error(min);
function maskReport(p,marks){
 const {D,d,support}=chart(p),R=new Uint8Array(p);
 if(!marks){
  const keys=Array.from({length:p},(_,x)=>+support(x,d));
  for(let t=1;t<p;t++)if(keys.every((y,x)=>y===+support(x,t)))R[t]=1;
  if(R.reduce((a,b)=>a+b,0)!==1||!R[d])throw Error(p);
 }else for(let t=1;t<p;t++)if(marks.every(x=>support(x,t)))R[t]=1;
 const A=new Set();for(const k of E){const x=D(k);if(R[x])A.add(k);if(R[p-x])A.add(-k);}
 return A;
}
const A=maskReport(3307),B=maskReport(3313);
if(A.size!==276||B.size!==280||String([...A].filter(k=>B.has(k)))!==String(win))
 throw Error('two full supports');
const X=maskReport(3917,[812,2597]),Y=maskReport(3923,[24,818]);
if(String([...X].filter(k=>Y.has(k)))!==String(win))throw Error('four named bits');
```
