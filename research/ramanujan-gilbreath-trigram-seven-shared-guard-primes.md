# Exact guard-prime count for the span-116 trigram pair: 7 free, 12 at separation 180

The [width-ten span-116 pair](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md) has 22 required offsets and 96 unwanted odd interior sites across two windows. Fix the base wheel at the primes through 19. Count *distinct additional primes* used to force every unwanted site composite, remaining admissible at all required sites. The exact minimum is **12** when A₁₈ comes first and the starts are separated by **180**. When separation is free, the exact minimum is **7**, even requiring that A₁₈'s three known near-hit extras are already killed by the base wheel. This counts specified divisibility guards, not probable primes or actual windows.

## Seven guards when start separation can change

For each single template, the [independent optimal guard census](https://github.com/eliottcassidy2000/math/blob/f8d31155743827c798d7d2b157e316977313b2b6/research/ramanujan-gilbreath-trigram-wheel-rank-and-extra-offsets.md) already forces at least seven new primes. To attain seven *jointly*, start with 5,414,597 for A₁₈ and 3,951,917 for B₁₈ modulo 9,699,690. Use the same seven guard primes in order 23,29,31,37,127,131,137. Prescribe the start's **negative** residue as follows on each side:

| | 23 | 29 | 31 | 37 | 127 | 131 | 137 |
|---|---:|---:|---:|---:|---:|---:|---:|
| A₁₈ | 12 | 15 | 24 | 30 | 60 | 84 | 96 |
| B₁₈ | 12 | 3 | 30 | 23 | 36 | 72 | 84 |

These choices cover every leftover site and never a required one. CRT yields starts a=11403306723803023217 and b=1166388506549293997 modulo 16913858387790253890, hence a positive separation H=6676940170536524670 with A first. This is an explicit admissible separation, **not** a claim that it is the shortest separation attaining seven. Both windows use one progression for the starting parameter, with the second offset by H. Properly combining the residues matters: minimizing each side without matching the prime names would not prove a seven-prime joint budget.

## Twelve guards at separation 180

Translate every B₁₈ offset by 180, and use one start variable. Through 19 there are 32 allowed phases. For each actual leftover set, a new prime p≤296 can cover at most one allowed residue block. A prime above 296 covers at most one site and is always available for a singleton. Thus the minimum is the leftover count minus the maximum of |∪G|−number of chosen groups, using at most one group per prime. The replay searches all phases and all such group choices. An admissible upper bound on further saving is the sum over remaining primes of (maximum number of newly covered sites minus one), with negative terms replaced by zero; future additions can only make those new-site counts smaller. Discarding a group that currently adds only one site is safe because an unused large prime can cover that site for the same budget.

Nine phases achieve the minimum twelve. At phase 549947, ten guards cover all but offsets 192 and 264. The exact guard primes and *positive start residues* for those ten are (29,14), (31,7), (67,62), (71,62), (103,43), (113,57), (23,14), (43,31), (61,32), (37,7); the two leftover singleton sites can use 47 and 53 respectively. This optimum is not a count of uncovered sites at any one intermediate wheel cutoff. For example, [equal through-31 coverage can leave different costs](https://github.com/eliottcassidy2000/math/blob/f2cee877c4225cd2dcd74c76be642e471246dd1b/research/gilbreath-trigram-composite-guard-ranking-through-29-and-100-trillion.md). The [guard-cover card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/guard-cover-on-a-shared-prime-wheel.md) records the distinction between a marginal score and the actual remaining addresses.

In either construction, all 22 required forms remain admissible: primes through 19 and the guard primes are checked, and any other prime exceeds the number of forms. Dickson would give infinitely many actual pairs; the guards themselves certify only the omitted integers, once they are larger than their divisors. There is no unconditional prime-window claim.

```js
const P=[2,3,5,7,11,13,17,19],D=a=>{let t=0;return [0,...a.map(x=>t+=2*x)]};
const A=b=>D([1,2,4,6,b,2,4,b,2,1]), B=b=>D([1,2,4,b,2,4,6,b,2,1]);
function profile(sets,required=sets.flat()){
 const E=sets.map(a=>Array.from({length:a.at(-1)/2-1},(_,i)=>2+2*i).filter(i=>!a.includes(i)));
 let M=1,R=[0];
 for(const p of P){let b=new Set(required.map(t=>(p-t%p)%p)),S=[];for(const x of R)for(let j=0;j<p;j++){let v=x+j*M;if(!b.has(v%p))S.push(v);}M*=p;R=S;}
 const stats=[],hist={},pareto={},miss=[],best=[];
 for(const r of R){
  const left=E.map(a=>a.filter(t=>P.every(p=>(r+t)%p!==0)));let c=left.map(a=>a.length),s=c.reduce((x,y)=>x+y);
  hist[s]=(hist[s]??0)+1;const k=c.join();pareto[k]=(pareto[k]??0)+1;
  stats.push({r,c,s,left});
 }
 stats.sort((a,b)=>a.s-b.s||a.r-b.r);
 const nd=Object.keys(pareto).map(k=>k.split(",").map(Number)).filter(c=>!stats.some(a=>a.c.every((x,i)=>x<=c[i])&&a.c.some((x,i)=>x<c[i])));
 return {M,N:R.length,E,stats,hist,nd};
}function shifted(O,E,P){
 let M=1,R=[0];for(const p of P){let ban=new Set(O.map(t=>(p-t%p)%p)),V=[];
 for(const r of R)for(let j=0;j<p;j++){let k=r+j*M;if(!ban.has(k%p))V.push(k);}R=V;M*=p;}
 return R.map(r=>[r,E.filter(x=>P.every(p=>(r+x)%p))]);
}
const off=a=>Array.from({length:(a.at(-1)-a[0])/2-1},(_,i)=>a[0]+2+2*i).filter(z=>!a.includes(z));
function gfast(E,O,minP=23){
 const V=[...new Set(E.flat())],p=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;},opt=[];
 function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
 for(let q=minP;q<=Math.max(...O);q+=2)if(p(q)){let bans=new Set(O.map(x=>x%q)),rows=new Map;for(let i=0;i<V.length;i++)if(!bans.has(V[i]%q)){let a=V[i]%q;rows.set(a,(rows.get(a)??0n)|(1n<<BigInt(i)));}let R=[...rows].filter(x=>pop(x[1])>1);if(R.length)opt.push([q,R]);}
 opt.sort((a,b)=>Math.max(...b[1].map(x=>pop(x[1])))-Math.max(...a[1].map(x=>pop(x[1])))||a[1].length-b[1].length);
 let best=0,plan=[],vis=0,mem=opt.map(()=>new Map());
 function go(i,m,ch,gain){
  vis++;
  if(gain>best){best=gain;plan=ch.slice();}
  if(i===opt.length)return;
  let upper=0;for(let j=i;j<opt.length;j++)upper+=Math.max(0,...opt[j][1].map(q=>pop(q[1]&~m)-1));
  if(gain+upper<=best)return;
  if((mem[i].get(m)??-1)>=gain)return;mem[i].set(m,gain);
  const [p,R]=opt[i], V=R.map(([r,q])=>[r,q,pop(q&~m)-1]).sort((a,b)=>b[2]-a[2]);
  for(const [r,q,x] of V)if(x>0){ch.push([p,r]);go(i+1,m|q,ch,gain+x);ch.pop();}
  go(i+1,m,ch,gain);
 }
 go(0,0n,[],0);return [V.length-best,plan,vis];
}

const a=A(18),b=B(18),phaseA=5414597,phaseB=3951917;
const Q=[23,29,31,37,127,131,137],dA=[12,15,24,30,60,84,96],dB=[12,3,30,23,36,72,84];
function crt(r,d){
 let x=BigInt(r),M=9699690n;
 for(let i=0;i<Q.length;i++){
  const p=BigInt(Q[i]);let j=0n;while((x+M*j+BigInt(d[i]))%p)j++;
  x+=M*j;M*=p;
 }
 return [x,M];
}
function verify(r,O,M,primes){
 for(const p0 of primes){const p=BigInt(p0);if(O.some(t=>(r+BigInt(t))%p===0n))throw Error("required prime blocked");}
 if(off(O).some(t=>!primes.some(p=>(r+BigInt(t))%BigInt(p)===0n)))throw Error("extra not guarded");
}
const [ra,M]=crt(phaseA,dA),[rb]=crt(phaseB,dB),H=(rb-ra+M)%M;
if(H!==6676940170536524670n)throw Error("CRT separation");
verify(ra,a,M,[...P,...Q]);verify(rb,b,M,[...P,...Q]);

const B180=b.map(t=>t+180),O=[...a,...B180],E=[...off(a),...off(B180)],bank=shifted(O,E,P);
let best=96,winners=[];
for(const [r,Eleft] of bank){
 const [c]=gfast([Eleft],O);
 if(c<best){best=c;winners=[];}if(c===best)winners.push(r);
}
if(best!==12||bank.length!==32||winners.length!==9||!winners.includes(549947))throw Error("fixed separation");

```

## With seven guards, smallest possible cap and separation

The smallest possible largest new prime is **47**: seven distinct primes above 19 need at least 47, and the full optimum is attained with exactly 23,29,31,37,41,43,47. The guard catalogue at that cap has 58 complete start residues for A and 200 for B modulo **614889782588491410**, including 13 A phases that kill its three known extra offsets already through 19. Compare these exact residues on the same CRT modulus, not just their scores:

| Condition at cap 47 using seven new primes | A first | B first |
|---|---:|---:|
| No targeting constraint | **15,084,175,781,610** | 71,039,696,579,280 |
| A must already forbid offsets 20,56,72 in the old wheel | 787,945,423,864,380 | **235,141,302,597,420** |

These are smallest positive disjoint separations in the indicated models, and improve the earlier large-cap witness. In the first row the optimal representatives are 56,668,164,551,561,597 (A) and 56,683,248,727,343,207 (B). Unlike optimizing only the four shared-wheel holes, **every unwanted offset in both windows** is guarded here. This remains a residue certificate, not a realization.

For the exhaustive step use only the single-window phases already proved capable of reaching the seven-guard minimum. At each leaf choose one uncovered offset and branch over its possible primes not yet used; at each prime the residue is then forced. This enumerates all complete certificates, since any such certificate includes at least one of these guards. In contrast to the minimal-count pass, keep even guards that newly cover only one site, and do not memoize merely by the covered offsets: two histories can give different start residues. Deduplicate only at the completed CRT modulus. The relative separation is the positive residue of the second start minus the first, increased by the modulus if necessary for disjointness.

```js
const P=[2,3,5,7,11,13,17,19],D=a=>{let t=0;return [0,...a.map(x=>t+=2*x)]};
const A=b=>D([1,2,4,6,b,2,4,b,2,1]), B=b=>D([1,2,4,b,2,4,6,b,2,1]);
function profile(sets,required=sets.flat()){
 const E=sets.map(a=>Array.from({length:a.at(-1)/2-1},(_,i)=>2+2*i).filter(i=>!a.includes(i)));
 let M=1,R=[0];
 for(const p of P){let b=new Set(required.map(t=>(p-t%p)%p)),S=[];for(const x of R)for(let j=0;j<p;j++){let v=x+j*M;if(!b.has(v%p))S.push(v);}M*=p;R=S;}
 const stats=[],hist={},pareto={},miss=[],best=[];
 for(const r of R){
  const left=E.map(a=>a.filter(t=>P.every(p=>(r+t)%p!==0)));let c=left.map(a=>a.length),s=c.reduce((x,y)=>x+y);
  hist[s]=(hist[s]??0)+1;const k=c.join();pareto[k]=(pareto[k]??0)+1;
  stats.push({r,c,s,left});
 }
 stats.sort((a,b)=>a.s-b.s||a.r-b.r);
 const nd=Object.keys(pareto).map(k=>k.split(",").map(Number)).filter(c=>!stats.some(a=>a.c.every((x,i)=>x<=c[i])&&a.c.some((x,i)=>x<c[i])));
 return {M,N:R.length,E,stats,hist,nd};
}function guards(E,O){
 let F=[...new Set(E.flat())],locked=F.filter(x=>O.includes(x)),V=F.filter(x=>!O.includes(x)),p=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;},opt=[];
 for(let q=23;q<=Math.max(...O);q+=2)if(p(q)){let bans=new Set(O.map(x=>x%q)),rows=new Map;for(let i=0;i<V.length;i++)if(!bans.has(V[i]%q)){let a=V[i]%q;rows.set(a,(rows.get(a)??0n)|(1n<<BigInt(i)));}let R=[...rows].filter(x=>pop(x[1])>1);if(R.length)opt.push([q,R]);}
 let best=0,plan=[];
 function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
 function go(i,m,ch){
  let gain=pop(m)-ch.length;
  if(gain>best){best=gain;plan=ch.slice();}
  if(i===opt.length)return;
  go(i+1,m,ch);
  for(const [r,q] of opt[i][1])if(pop(q&~m)>1){ch.push([opt[i][0],r]);go(i+1,m|q,ch);ch.pop();}
 }
 go(0,0n,[]);return [V.length-best,plan,locked];
}const pp=[];for(let p=23;p<=137;p+=2){let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}if(prime)pp.push(p);}
function supports(V,O,phase,cap){
 const U=pp.filter(p=>p<=cap),opts=V.map(()=>[]),ans=[],mem=new Set;
 for(let i=0;i<U.length;i++){
  const p=U[i],id=1n<<BigInt(i),ban=new Set(O.map(x=>x%p)),G=new Map;
  for(let j=0;j<V.length;j++)if(!ban.has(V[j]%p)){const r=V[j]%p;G.set(r,(G.get(r)??0n)|(1n<<BigInt(j)));}
  for(let j=0;j<V.length;j++)if(G.has(V[j]%p))opts[j].push([p,V[j]%p,G.get(V[j]%p),id]);
 }
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 function visit(left,used,plan){
  if(!left){if(plan.length!==7)throw Error("local lower bound");ans.push([phase,plan]);return;}
  if(plan.length===7)return;
  
  let O;
  for(let i=0;i<V.length;i++)if((left>>BigInt(i))&1n){const q=opts[i].filter(p=>!(p[3]&used));if(!q.length)return;if(!O||q.length<O.length)O=q;}
  for(const [p,r,m,d] of O)visit(left&~m,used|d,[...plan,[p,r]]);
 }
 visit((1n<<BigInt(V.length))-1n,0n,[]);return ans;
}
const AA=A(18),BB=B(18),a=profile([AA]).stats.filter(x=>guards(x.left,AA)[0]===7),b=profile([BB]).stats.filter(x=>guards(x.left,BB)[0]===7);
function crt(r,plan){let x=BigInt(r),M=9699690n;for(const [p0,u0] of plan){const p=BigInt(p0),u=BigInt(u0);let j=0n;while((x+M*j+u)%p)j++;x+=M*j;M*=p;}return[x,M];}
function catalogue(states,O){
 const raw=states.flatMap(x=>supports(x.left[0],O,x.r,47));
 return [...new Map(raw.map(([r,p])=>{const [x,M]=crt(r,p);return[String(x),[x,M,r,p]];})).values()];
}
const Ac=catalogue(a,AA),Bc=catalogue(b,BB),Af=Ac.filter(t=>t[2]===5414597);
function nearest(A,B){
 let best=null;
 for(const a of A)for(const b of B){let z=(b[0]-a[0]+a[1])%a[1];if(z<=116n)z+=a[1];if(best===null||z<best)best=z;}
 return best;
}
if(String([Ac.length,Bc.length,Af.length])!=="58,200,13")throw Error("phase counts");
if(String([nearest(Ac,Bc),nearest(Bc,Ac),nearest(Af,Bc),nearest(Bc,Af)])!==
 "15084175781610,71039696579280,787945423864380,235141302597420")throw Error("separation");

```
