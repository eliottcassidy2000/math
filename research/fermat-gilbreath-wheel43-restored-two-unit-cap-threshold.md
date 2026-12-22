# Wheel 37/43 local-cap Gilbreath: sharp two-unit repair through depth 40

2026-12-22. Extend [Neményi's exact wheel-31 restored prime-only control](https://github.com/eliottcassidy2000/math/blob/6c0e83dad1a1ff1a474f230e5bcc41a4cbd75a13/research/nemenyi-gilbreath-local-cramer-wheel31-prime-only-control.md) and compare the [six-changed-label wheel-5 safety](https://github.com/eliottcassidy2000/math/blob/6c6e9043c783bd2d2240126cc80599741dcf93fa/research/nemenyi-gilbreath-local-cap-six-label-safety-rank600.md). These are countermodels to observation models, not counterexamples involving consecutive primes.

Write p_i for the actual odd primes, indexed p_0=3, p_10=37. Keep 2 and the actual odd prefix through 37, require every later increasing odd label s_i to be coprime to all primes <=37 and require s_i mod4=p_i mod4 at every index. Let C(x)=min(154,floor(log(x)^2)) for odd x>=11. Charge a positive **integer gap excess** max(0,s_i-s_(i-1)-C(s_(i-1))). The exact result:

* **No leading-wall failure through full depth 40 with total excess at most ONE**, even with unlimited changed indexed labels and no restoration condition. This excludes the strict-cap model and also every single extra unit anywhere before that depth. The census has 5,133,633 retained-state transitions, with 528,975 zero-cost and 298,581 additional minimum-cost-one states at odd index 38. All candidates before depth 40 lie below 41^2, so wheel-37 labels in that search are literally primes.
* **TWO units suffice**, already at full depth 14, preserving the true prefix through 43 and hence admissible at wheels 37, 41, and 43. Replace the next label 47 with 59. Here gap 16 exceeds C(43)=14 by exactly two; the half-gap apex is 4, so the leading full difference is 7. Every earlier leading difference is 1. This requires no other enlarged local cap.
* After that single enlarged gap the sequence can restore to the real same-rank prime, then repeat the entire genuine exterior, at each of these higher wheels. The continuation preserves the exact indexed mod4 labels, every wheel condition, and the strict local and global caps except for the named two-unit local overshoot. It retains the global full-gap maximum 154 and terminal p_(2^20)=16,290,089.

| wheel | earliest restoration odd index | prime restored | maximum altered gap | checksum of tail from index13 |
|---:|---:|---:|---:|---:|
| 37 | 26166 | 302111 | 70 | 63365065 |
| 41 | 38300 | 457789 | 70 | 1661631702 |
| 43 | 49477 | 604997 | 70 | 1087209635 |

These restoration optima are for the fixed start s_13=59 and strict subsequent cap, not over all cost-two initial controls. No assertion of strict-cap failure at a later depth. The cost-two threshold IS exact for the first-failure search through depth 40. A beam/random search did not find a strict-cap control beyond that census; those unsuccessful heuristics are not exclusions.

## Why a truncated edge is an exact continuation state

Let h_i=(s_(i+1)-s_i)/2, and let h_i(t) denote its absolute-difference triangle. If the first t+1 full leading values have remained 1, the next one remains 1 iff the corresponding h_0(t) is 0 or1. Thus a half-gap apex above1 is exactly the first event to detect.

On appending one new half-gap g, the new right edge is B_0=g, B_r=|B_(r-1)-A_(r-1)|, where A is the preceding right edge. The exact indexed mod4 tape fixes the parity of every h entry, by Pascal XOR. Store A only through its *last value above1*: every later entry is 0 or1, hence known from its parity. Once the new B is <=1 and the old A is already in its omitted tail, all later B values are <=1 and their values follow from the known parity row. Thus (last physical label, truncated integer right edge) determines every future transition. If two paths share this state, retain the path with minimum accumulated excess. These are exact equivalence and dominance rules, not heuristic pruning. The cost really is a sum over places, not a count of altered labels.

The one-unit safety result extends to every higher wheel whose whole true small-prime prefix is preserved, since it is a restriction of this wheel-37 search. The result does not show that every possible state can restore, and does not need that condition.

## Exact replay

The logarithm bank uses lower and upper rational atanh-series bounds. Twelve positive terms at 10^12 precision bound log(x)=k log(2)+log(x/2^k), where both series arguments lie in [0,1/3]. Add twelve rounding units and a geometric tail bound to the lower sum for the upper bound. Squaring verifies that the capped floor agrees for EVERY odd x from 3 through 300,000; monotonicity gives C=154 beyond. The full real exterior through odd index 2^20 is also replayed below. No floating-point comparison is relied on.

```js
const M=16300000,f=new Uint8Array(M+1);
for(let q=2;q*q<=M;q++)if(!f[q])for(let y=q*q;y<=M;y+=q)f[y]=1;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
const Q=1000000000000n,terms=12n;
function bounds(a,b){
 let l=0n,x=a,y=b;
 for(let j=0n;j<terms;j++){l+=2n*Q*x/((2n*j+1n)*y);x*=a*a;y*=b*b}
 let den=(2n*terms+1n)*y*(b*b-a*a);
 return[l,l+terms+(2n*Q*x*b*b+den-1n)/den]
}
let l2=bounds(1n,3n),C=new Uint8Array(300001);
for(let x=3;x<=300000;x+=2){
 let k=31-Math.clz32(x),b=1n<<BigInt(k),[l,h]=bounds(BigInt(x)-b,BigInt(x)+b);
 l+=BigInt(k)*l2[0];h+=BigInt(k)*l2[1];
 let L=Math.min(154,Number(l*l/(Q*Q))),H=Math.min(154,Number(h*h/(Q*Q)));
 if(L!==H)throw Error("ambiguous floor");C[x]=L;
}
if(C[299999]!==154)throw Error("monotone cap");
let cap=x=>x>=300000?154:C[x],maxReal=0;
for(let i=1;i<=2**20;i++){
 let g=p[i]-p[i-1];maxReal=Math.max(maxReal,g);
 if(p[i-1]>=11&&g>cap(p[i-1]))throw Error("actual cap "+i)
}
if(p[2**20]!==16290089||maxReal!==154)throw Error("exterior");
// Full leading failure in the cost two candidate, checked without compression.
let full=[2,...p.slice(0,13),59],depth=0,first=0;
while(full.length>1){full=full.slice(1).map((x,i)=>Math.abs(x-full[i]));depth++;
 if(!first&&full[0]!==1)first=depth;}
if(first!==14||full[0]!==7||p[12]!==43||59-43-cap(43)!==2||f[59])throw Error("witness");
// Parity/truncated-state safety certificate for total integer excess <= 1.
let k=p.indexOf(37),P=[[]],A=[],limit=39;
for(let i=1;i<=limit;i++){
 let g=(p[i]-p[i-1])/2,par=[g%2];
 for(let r=1;r<i;r++)par.push(par[r-1]^P[i-1][r-1]);P.push(par);
 if(i<=k){let B=[g];for(let r=1;r<i;r++)B.push(Math.abs(B[r-1]-A[r-1]));
  if(B.at(-1)>1)throw Error("true prefix");A=B}
}
while(A.length&&A.at(-1)<=1)A.pop();
let state=new Map([[37,new Map([[String.fromCharCode(...A),0]])]]),tot=0,maxX=0;
for(let i=k+1;i<=limit;i++){
 let ns=new Map,nb=P[i-1],attempt=0,n0=0,n1=0;
 for(let [x,ms] of state){
  maxX=Math.max(maxX,x);
  if(x+cap(x)+1>=41**2)throw Error("cannot use primes instead of wheel");
  let opts=[];
  for(let y=x+1;y<=x+cap(x)+1;y++)if(!f[y]&&y%4===p[i]%4){
   let d=ns.get(y);if(!d&&i<limit){d=new Map;ns.set(y,d)}
   opts.push([y,Math.max(0,y-x-cap(x)),d]);
  }
  for(let [s,c0] of ms)for(let [y,c,d] of opts){
   if(c+c0>1)continue;attempt++;let a=(y-x)/2,arr=[a],last=a>1?0:-1;
   for(let r=1;r<i;r++){
    if(r>=s.length+1&&a<=1)break;
    a=Math.abs(a-(r<=s.length?s.charCodeAt(r-1):nb[r-1]));
    arr.push(a);if(a>1)last=r
   }
   if(last===i-1)throw Error("hot apex");
   if(i===limit)continue;
   let u=String.fromCharCode(...arr.slice(0,last+1)),prior=d.get(u);
   if(prior===undefined||prior>c+c0)d.set(u,c+c0)
  }
 }
 if(i<limit)for(let v of ns.values())for(let c of v.values())c===0?n0++:n1++;
 if(i===38&&(n0!==528975||n1!==298581))throw Error("state census");
 tot+=attempt;if(i===limit)break;state=ns;
}
if(tot!==5133633||maxX!==617)throw Error("transition census");
console.log({tot,maxX,first,leading:full[0]});
// Reconstruct globally earliest strict restoration from the witnessed index13.
const lim=3000000,lb=(a,x)=>{let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m}return l};
function restore(c,k,x){
 let wheel=p.filter(q=>q<=c),blocked=new Uint8Array(lim+1),A=[[],[],[],[]];
 for(let q of wheel)for(let y=q;y<=lim;y+=q)blocked[y]=1;
 for(let y=3;y<=lim;y+=2)if(!blocked[y])A[y%4].push(y);
 let breaks=A.map(a=>a.flatMap((x,i)=>i+1<a.length&&a[i+1]-x>cap(x)?[i]:[]));
 let i0=lb(A[x%4],x);if(A[x%4][i0]!==x)throw Error("bad start");
 let rs=[[i0,i0]],layers=[rs],end=-1,maxRuns=1;
 for(let i=k;i<p.length-1;i++){
  let a=A[p[i]%4],q=lb(a,p[i]);
  if(a[q]===p[i]&&rs.some(([u,v])=>u<=q&&q<=v)){end=i;break}
  let nb=A[p[i+1]%4],b=breaks[p[i]%4],spans=[];
  function push(L,R){let u=lb(nb,L),v=lb(nb,R+1)-1;if(u>v)return;
   let last=spans.at(-1);if(last&&u<=last[1]+1)last[1]=Math.max(last[1],v);else spans.push([u,v]);}
  for(let [u,v] of rs){let pos=lb(b,u),l=u;
   while(pos<b.length&&b[pos]<v){let r=b[pos++];push(a[l]+1,a[r]+cap(a[r]));l=r+1}
   push(a[l]+1,a[v]+cap(a[v]));}
  if(!spans.length)throw Error("dead");rs=spans;layers.push(rs);maxRuns=Math.max(maxRuns,rs.length);
 }
 if(end<0)throw Error("no restore");
 let y=p[end],tail=[y];
 for(let i=end-1;i>=k;i--){
  let a=A[p[i]%4],idx=lb(a,y)-1,found=false;
  for(let [u,v] of [...layers[i-k]].reverse()){
   let r=Math.min(v,idx);if(r<u)continue;let x=a[r];if(x+cap(x)<y)continue;
   tail.push(x);y=x;found=true;break
  }if(!found)throw Error("back")
 }
 tail.reverse();let max=0,checksum=0,changed=0;
 for(let j=0;j<tail.length;j++){
  let y=tail[j],i=k+j;if(y%4!==p[i]%4||wheel.some(q=>y%q===0))throw Error("wheel");
  checksum=(checksum+Math.imul(j+1,y))>>>0;
  let prev=j?tail[j-1]:p[k-1],g=y-prev;
  if(g>cap(prev)+(j===0?2:0)||g<=0)throw Error("cap");max=Math.max(max,g);changed+=y!==p[i]
 }
 return {c,end,endpoint:p[end],max,checksum,maxRuns,changed}
}
for(let [c,end,cs] of [[37,26166,63365065],[41,38300,1661631702],[43,49477,1087209635]]){
 let r=restore(c,13,59);if(r.end!==end||r.checksum!==cs||r.max!==70)throw Error(JSON.stringify(r));
 console.log(r)
}
```

The reachable rank-restoration sets are exact unions of consecutive *indices* in each marked residue lane, not their interval hulls. A consecutive source run projects its union of successor integer intervals [x+1,x+C(x)] into the next lane. Split at all source breaks where consecutive x's differ by more than C(x); monotonicity of C ensures no hidden overlap ambiguity. Merge only actual overlapping/adjacent projected intervals. The least index where the real prime is in the reachable set is the first restoration. Backtracking the largest source < next label is sound because x+C(x) is increasing. All targets below the first restoration lie below the cutoff, and any monotone path to such a target cannot have left the cutoff earlier.

## Three archive mechanisms and next proof step

* [October knight-tour ring forcing and anti-Rédei](https://github.com/eliottcassidy2000/math/commit/0fba6c30eeeec05e4c6f3ec5002349c8f9fa1bc3): the two-ring frame has four forced 12-cycles even though the local degree budget admits a 2-factor. This makes the distinction between local feasibility and actual global completion concrete. Here a local wheel and gap certificate is not enough without same-rank restoration.
* [July Lonely Runner formal interval membership](https://github.com/eliottcassidy2000/math/commit/0ca010f04752fbfe9a42110ba66af47d3dc93f80): the formal real-region proof retained the actual intervals before folding and proved a membership semantics theorem. In our discrete restoration, the exact intervals must likewise be in the marked lane indices rather than hulls of endpoints.
* [November ternary tournament ribbon packing and finite-state rank drop](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16): a marked return-profile automaton is smaller than the raw word space, but observing count alone loses the successor behavior. Here the whole truncated edge, not the apex alone or the count of altered labels, gives an exact continuation class.

The concurrent [Principia-derived three-state Collatz source classification](https://github.com/eliottcassidy2000/math/blob/aa50a826a3c660df3de346d0c21e886b2aff4c8a/research/riemann-qpoly-complete-three-state-positive-source-classification.md) uses normalized exact state transitions and the physical source. Our DP uses a rank-dependent state (not an assertion of bounded automaton size for primes). The common requirement is that the state contain every future-observable quantity. Next: improve the exact state quotient or reverse search to find a strict-cap control at wheel37+ beyond depth40, or to obtain a uniform local-cap safety certificate. The deficit of two is an exact finite barrier, not an infinite proof and not an actual-prime counterexample.
