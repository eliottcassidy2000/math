# Cap-twelve prime runs: minimum odd guard banks and the 10^41 height exclusion

The [December 14 rook-fiber audit](https://github.com/eliottcassidy2000/math/blob/268a60c8426c45d4c4419481bfc9be60c3fd0403/research/gilbreath_cap_twelve_165_site_rook_20261214.md) already proved the 165-prime wheel ceiling, 16 shapes up to reflection, and an actual exclusion through 10^33. The [independent 64-address replay](https://github.com/eliottcassidy2000/math/blob/ae84c2940eadd001daba4fa1d731752d74a4859d/research/heraclitus_gap_twelve_165_ceiling_and_64_start_classes.md) furnished the 32 oriented templates, CRT classes and an exclusion below 10^30, which was weaker than that archive result. The new height bound here is **below 10^41**, and the two odd guard banks below are sharp.

## Unique minimum sparse guard banks

For a 165-site extremizer S, consider the unmarked even offsets x in the 12-unit halos on both sides, or those halos plus all unmarked offsets inside the run. Odd offsets are covered by parity. An odd prime is a **forced guard** for x exactly when S occupies all but one residue modulo that prime, and x fills the last missing class. This leans on allowing arbitrary CRT starts compatible with the marked residues; a hand-picked phase could cover more. If no selected prime forces an offset, one can select a class at each of those primes in which both S and x survive, and CRT combines them. A candidate forced guard prime is at most 166, since there are only 166 sites in S union {x}. Consequently the following minimization checks all primes, not just a chosen prefix.

- Halos alone, all 32 oriented templates: **5** odd primes, uniquely `3,5,7,13,17`. Each is the only guard for at least one halo offset.
- Full interior and halos, all 32 templates: **14** odd primes, uniquely `3,5,7,11,13,17,19,23,29,31,37,41,47,61`.

In 30 templates each of those 14 primes has a private omitted site. In the remaining reflection pair, 13 primes have private sites. The three residual offsets in one orientation are 580, 810 and 994; their guard lists are {23,53}, {23,73} and {23,43}. Only 23 covers all three by itself; the other orientation reflects these sites about the diameter 1066. This explains the same optimum in both exceptional layouts without treating 23 as a private-site guard there. The argument concerns automatic compositeness of all unmarked sites once the marked values are prime, not their simultaneous primality.

## New start-height exclusion

For each of the 64 named residues a modulo M=61#, write the positive start as a+Mt. Translate each remaining prime wheel into a list of allowed t classes. Sort the local filters by increasing allowed density. Repeatedly extend the normalized CRT class of t by the next named prime; discard its least nonnegative representative as soon as it exceeds floor((X−1−a)/M), since further lifts add nonnegative multiples. As soon as the period exceeds that bound, at most one t in that class remains. Test it against the rest of the wheels. At X=10^37 the recursion visits 489,050 states over the 64 classes. After eight primes on each branch there are 112,266 individual candidates left to test; prime 149 suffices. At X=10^41 the corresponding figures are 41,899,458 states, ten primes per branch, 11,286,706 candidates, and maximum prime 163. **None survive either calculation.** The small-prime exceptions are the initial 30-site block (including 2) and the 32-site block through 293, already shorter than 165. Thus the actual upper bound for starts below 10^41 is 164. The unconditional global upper bound is still 165.

## Full replay (JavaScript)

```js
const assert=b=>{if(!b)throw Error("certificate mismatch");};
const primes=Array.from({length:250},(_,i)=>i+2)
 .filter(p=>!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
const G=12,N=165,P=9699690,A=new Uint8Array(P),seen=new Set(),ext=new Map();
for(const p of primes.filter(p=>p<=19))for(let i=0;i<P;i+=p)A[i]=1;
let base=[],v=[],baseMax=0;
function flush(){baseMax=Math.max(baseMax,v.length);if(v.length>=N)base.push(v.map(x=>x-v[0]));v=[];}
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){
 if(v.length&&x-v.at(-1)>G)flush();v.push(x);
}
flush();
function walk(v){
 const k=v.join();if(seen.has(k))return;seen.add(k);
 const p=primes.find(p=>p>19&&p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(p===undefined){ext.set(k,v);return;}
 for(let r=0;r<p;r++){
  let w=[];const cut=()=>{if(w.length>=N)walk(w.map(x=>x-w[0]));w=[];};
  for(const x of v)if(x%p!==r){if(w.length&&x-w.at(-1)>G)cut();w.push(x);}
  cut();
 }
}
base.forEach(walk);
assert(baseMax===214&&base.length===18&&seen.size===94&&ext.size===32);
let classes=[],M;
for(const [k,S] of ext){
 assert(S.length===N&&S.at(-1)===1066);
 const refl=S.map((_,i)=>1066-S[N-1-i]).join();
 assert(k!==refl&&ext.has(refl));
 let W=[0n];M=1n;
 const wheels=primes.filter(p=>p<=61).map(p=>[p,new Set(S.map(x=>x%p))]);
 for(const [p,r] of wheels){
  assert(p-r.size===(p===59?2:1));
  let next=[];
  for(const a of W)for(let j=0;j<p;j++){
   const b=a+BigInt(j)*M;
   if(!r.has((p-Number(b%BigInt(p)))%p))next.push(b);
  }
  W=next;M*=BigInt(p);
 }
 assert(W.length===2);for(const a of W)classes.push([a,S]);
 let guard=0,marks=new Set(S);
 for(let x=-12;x<=1078;x++)if(!marks.has(x)){
  const w=wheels.find(([p,r])=>r.size===p-1&&!r.has((x%p+p)%p));
  assert(w!==undefined);guard=Math.max(guard,w[0]);
 }
 assert(guard===61);
}
assert(M===117288381359406970983270n&&new Set(classes.map(([s])=>s.toString())).size===64);

const haloBank=[3,5,7,13,17], fullBank=[3,5,7,11,13,17,19,23,29,31,37,41,47,61];
const expected=(a,b)=>assert(a.join()===b.join());
let exceptional=[];
function minForced(S,both){
 const marked=new Set(S), necessary=new Set(), lists=[];
 const cand=primes.filter(p=>p>2&&p<=S.length+1).map(p=>[p,new Set(S.map(x=>x%p))]).filter(([p,r])=>r.size===p-1);
 for(let x=-12;x<=1078;x+=2)if(!marked.has(x)&&(both||x<0||x>1066)){
  let g=cand.filter(([p,r])=>!r.has((x%p+p)%p)).map(z=>z[0]);
  assert(g.length>0);lists.push([x,g]);if(g.length===1)necessary.add(g[0]);
 }
 const rem=lists.filter(([,g])=>!g.some(p=>necessary.has(p)));
 if(rem.length>0){
   assert(both&&necessary.size===13);
   const one=rem[0][1].filter(p=>rem.every(([,g])=>g.includes(p)));
   expected(one,[23]);necessary.add(23);exceptional.push(rem.map(([x,g])=>[x,g]));
 }
 assert(lists.every(([,g])=>g.some(p=>necessary.has(p))));
 return [...necessary].sort((a,b)=>a-b);
}
for(const S of ext.values()){expected(minForced(S,false),haloBank);expected(minForced(S,true),fullBank);}
assert(exceptional.length===2);
assert(exceptional.map(z=>z.map(a=>a[0]).join()).sort().join("|")==="580,810,994|72,256,486");

function heightCertificate(H){
 let checks=0,nodes=0,surv=0,maxScreen=0,depthHist={};
 for(const [a,S] of classes){
  const T=(H-1n-a)/M;
  const r=primes.filter(p=>p>61).map(p=>{
   const q=BigInt(p),allowed=new Uint8Array(p).fill(1);
   const aa=Number(a%q),mm=Number(M%q);let inv=1;
   while(mm*inv%p!==1)inv++;
   for(const v of S)allowed[(((-aa-v)*inv)%p+p)%p]=0;
   const choices=Array.from(allowed.entries()).filter(([,z])=>z).map(([i])=>i);
   return {p,q,allowed,choices};
  }).sort((a,b)=>a.choices.length*b.p-b.choices.length*a.p||a.p-b.p);
  let period=1n,d=0,jump=[];
  for(;period<=T;d++){
   const {p,q}=r[d];let y=1;
   while(Number(period%q)*y%p!==1)y++;
   jump.push([period,y]);period*=q;maxScreen=Math.max(maxScreen,p);
  }
  depthHist[d]=(depthHist[d]??0)+1;
  const rest=r.slice(d);
  function scan(x,i){
   nodes++;
   if(i===d){
    checks++;
    for(const {p,q,allowed} of rest)if(!allowed[Number(x%q)]){maxScreen=Math.max(maxScreen,p);return;}
    surv++;return;
   }
   const {p,q,choices}=r[i],[m,iv]=jump[i],ax=Number(x%q);
   for(const y of choices){const t=x+m*BigInt((iv*(y-ax)%p+p)%p);if(t<=T)scan(t,i+1);}
  }
  scan(0n,0);
 }
 return {checks,nodes,surv,depthHist,maxScreen};
}

const ans=heightCertificate(10n**37n);
assert(ans.checks===112266&&ans.nodes===489050&&ans.surv===0&&ans.depthHist[8]===64&&ans.maxScreen===149);
const high=heightCertificate(10n**41n);
assert(high.checks===11286706&&high.nodes===41899458&&high.surv===0&&high.depthHist[10]===64&&high.maxScreen===163);

```
