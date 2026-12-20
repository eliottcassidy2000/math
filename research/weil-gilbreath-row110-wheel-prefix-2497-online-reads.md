# Row 110 from the 47-wheel and 2,497 online magnitude queries

**Finite result.** Given the standard coarse bands and parities of the first 262,144 consecutive odd-prime half-gaps, plus the starting prime **3**, the algorithm below asks for only **2,497 individual exact magnitudes**. It uses neither any internal prime position nor the terminal prime as an observation. Membership tests use only the odd primes ≤47; there are no full primality or gap-adjacency tests. The resulting box (even after forgetting its wheel correlations) has the identical whole row 110, parity-lane caps (2,1), a safe earlier leading wall, and a binary row at 112.

The raw tape ends at 3,681,151, which is checked only by the fixture that produces the coarse data and simulated query replies. The 262,144 sites split into 49,779 singleton coarse colors, 186,448 new singleton heights inferred from the 47-wheel, 2,497 queried exact heights, and **23,420 remaining genuine two-choice sites in the final product box**. The 23,420 alternatives are independent in that *relaxed box*, not in the wheel-compatible set.

## Prefix position replaces an endpoint register

Let the ith raw height be \(\ell_i+2e_i\) where \(e_i\in\{0,1\}\); a singleton band forces \(e_i=0\). With \(b_t=3+2\sum_{i<t}\ell_i\) and \(k_t=\sum_{i<t}e_i\), the tth prime position must equal \(b_t+4k_t\). Starting with \(k_0=0\), construct the layered directed graph whose next state stays or advances by one according to the coarse band and whose physical position survives the wheel. An odd test prime itself is allowed. By induction each forward state is exactly a feasible prefix endpoint in the relaxed wheel model. Keep every terminal state (no presumed value). Backward reachability then classifies every height as lower-only, upper-only, or still ambiguous. This computes **exact per-site projections of the wheel model**, not merely projections of independent tests. The scan visits 304,474 state occurrences across all layers including the root; no layer has more than four reachable positions. This narrowness is a measured feature, not a bound for arbitrary coarse tapes. There happens to be exactly one terminal state.

This globalizes the small-wheel idea in [Erdős's local period-six and period-eight seams](https://github.com/eliottcassidy2000/math/blob/82aff53275d99d956d5cc6ed37faaad9c1801a31/research/erdos-gilbreath-mixed-period-dyadic-extinction-and-coarse-seams.md) without assuming periodicity, known final position, or consecutiveness of alternate candidates. It also changes the observation model from [Gauss's 109,517-omission online acquisition](https://github.com/eliottcassidy2000/math/blob/534888b9172107a6579c1a43de01eb54c5efcdbe/research/gauss-gilbreath-row110-online-109517-unread.md), so do not compare the query counts as bounds in the same model.

## Transfer to the absolute differences

Apply Gauss's sound one-step and shared-middle two-step interval bounds to the projected product. When a required wall cell or row-110 output is unresolved, trace one ambiguous site backwards, query it, and narrow its box. The one-step bound is exact for independent parity intervals. For the two-step calculation use \(||a-b|-|c-b||=\min(|a-c|,|a+c-2b|)\). The upper extremum occurs at a shared-middle endpoint by monotonicity away from midpoint; for a fixed middle endpoint it is the greater of the two far-minus-near values. The lower extremum follows from minimizing each of the two terms individually over the Cartesian product. A two-step refinement only narrows earlier enclosures; therefore confirmed cells are never invalidated. Incremental updates follow all possible one- and two-layer changes. The second replay builds every row from the final product from scratch; it has no access to query answers or prime tape beyond the final bounds. Using test primes through 1,021 instead, the same policy infers 210,614 heights from the wheel, asks 126 exact questions and leaves 1,625 two-choice sites; the row-112 conclusion is unchanged. This is a different bound with a larger arithmetic side bank. This verifies the finite seed only; there is no all-prime renewal claim.

## Replay

```js
function online(A,B,read,D=110){
const N=A.length,lo=[Uint8Array.from(A)],hi=[Uint8Array.from(B)];
const dist=(l,h,s)=>{if(l>0)return l;if(h<0)return -h;const r=(-l)&(s-1);return Math.min(r,s-r)};
const near=(l,h,v)=>v<l?l-v:v>h?v-h:(v-l)&1;
const top=(f,x,X,z,Z)=>Math.max(Math.max(f-x,X-f)-near(z,Z,f),Math.max(f-z,Z-f)-near(x,X,f));
function update(t,i){
 const a=lo[t-1],b=hi[t-1],x=a[i],y=a[i+1],X=b[i],Y=b[i+1];
 let L=Math.max((x^y)&1,x-Y,y-X),H=Math.max(X-y,Y-x);
 if(t>=2&&L<H){
  const a=lo[t-2],b=hi[t-2],x=a[i],y=a[i+1],z=a[i+2],X=b[i],Y=b[i+1],Z=b[i+2];
  H=Math.min(H,Math.max(top(y,x,X,z,Z),top(Y,x,X,z,Z)));
  L=Math.max(L,Math.min(dist(x-Z,X-z,2),dist(x+z-2*Y,X+Z-2*y,(x===X&&z===Z)?4:2)));
 }
 return L|(H<<8);
}
for(let d=1;d<=D;d++){const l=new Uint8Array(N-d),h=new Uint8Array(N-d);for(let i=0;i<N-d;i++){const v=update(d,i);l[i]=v&255;h[i]=v>>8;}lo.push(l);hi.push(h);}
let count=0,updated=0;
function refine(j){
 const x=read(j);if((x!==lo[0][j]&&x!==hi[0][j])||lo[0][j]===hi[0][j])throw Error(["bad",j]);
 lo[0][j]=hi[0][j]=x;count++;
 let f0=j,e0=j,f1=j+1,e1=j;
 for(let d=1;d<=D;d++){
   let l=Math.max(0,Math.min(e0>=f0?f0-1:N,e1>=f1?f1-2:N)),r=Math.min(N-d-1,Math.max(e0,e1));
   let s=N,e=-1;
   for(let i=l;i<=r;i++){
    updated++;const v=update(d,i),L=v&255,H=v>>8;
    if(L!==lo[d][i]||H!==hi[d][i]){s=Math.min(s,i);e=i;lo[d][i]=L;hi[d][i]=H;}
   }
   if(e<0&&e0<f0)break;f1=f0;e1=e0;f0=s;e0=e;
 }
}
function pick(d,i){
 let k=i;
 for(let t=d;t>0;t--){
  const a=lo[t-1],b=hi[t-1],x=b[k]>a[k],y=b[k+1]>a[k+1];
  if(y&&(!x||b[k+1]-a[k]>=b[k]-a[k+1]))k++;
 }
 if(lo[0][k]!==hi[0][k])return k;
 for(let j=i;j<=i+d;j++)if(lo[0][j]!==hi[0][j])return j;
 throw Error(["unresolved",d,i]);
}
for(let d=0;d<D;d++)while(hi[d][0]>1)refine(pick(d,0));
for(let i=0;i<N-D;i++)while(hi[D][i]!==lo[D][i])refine(pick(D,i));
return {count,updated,A:lo[0],B:hi[0],seed:lo[D]};
}
function independent(A,B,cap=110){
 const out=online(A,B,()=>{throw Error('unexpected query');},cap),s=out.seed;
 let c=[0,0];for(let j=0;j<s.length;j++)c[j&1]=Math.max(c[j&1],s[j]);
 let full;for(let d=cap;d<=128;d++){if(s[0]>1)throw Error('wall');if(full===undefined&&s.subarray(0,A.length-d).every(x=>x<=1))full=d;for(let j=0;j<A.length-d-1;j++)s[j]=Math.abs(s[j]-s[j+1]);}
 return {c,full};
}function sparse(lo,hi,allowed,first=3,last=null){
 const n=lo.length,L=[Int32Array.of(0)];let base=first,most=1,visits=1;
 for(let t=0;t<n;t++){
   base+=2*lo[t];const u=hi[t]!==lo[t],old=L[t],cand=[];
   for(let r of old){
      if(cand.at(-1)!==r&&allowed[base+4*r])cand.push(r);
      if(u&&allowed[base+4*(r+1)])cand.push(r+1);
   }
   L.push(Int32Array.from(cand));most=Math.max(most,cand.length);visits+=cand.length;
   if(cand.length===0||visits>12000000)throw Error(['frontier',t,cand.length,visits]);
 }
 let live=new Set(last===null?L[n]:[(last-base)/4]),force=0,ambiguity=0,pairs=0;
 if(live.size===1&&!L[n].includes([...live][0]))throw Error('endpoint unreach');
 for(let t=n-1;t>=0;t--){
   const next=new Set, u=hi[t]>lo[t];let a=false,b=false;
   for(const k of L[t]){if(live.has(k)){a=true;next.add(k);}if(u&&live.has(k+1)){b=true;next.add(k);}}
   if(u&&(!a||!b)){force++;if(a)hi[t]=lo[t];else if(b)lo[t]=hi[t];else throw Error('no transition');}
   if(a&&b)ambiguity++;
   live=next;
 }
 return {force,ambiguity,most,visits,lastStates:L[n].length};
}
function rough47(n){
 const A=new Uint8Array(n+1).fill(1);
 for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47])
  for(let i=2*p;i<=n;i+=p)A[i]=0;
 return A;
}
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}

function demo(){
 const {raw,lo,hi}=fixture();
 const M=rough47(3+2*hi.reduce((a,b)=>a+b,0));
 const x=sparse(lo,hi,M,3,null);
 const y=online(lo,hi,i=>raw[i]);
 const z=independent(y.A,y.B);
 if(x.force!==186448||x.most!==4||x.lastStates!==1||y.count!==2497||
    z.c.join()!=="2,1"||z.full!==112||
    raw.some((v,i)=>v!==y.A[i]&&v!==y.B[i])) throw Error("replay");
 return {x,queries:y.count,z};
}
console.log(demo());
```
