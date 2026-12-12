# Minimum modulus and cap–modulus frontier of the 106-site Gilbreath union

December 12, 2026. Work in the same fixed-base congruence model as [Riemann's exact count–cap frontier](https://github.com/eliottcassidy2000/math/commit/a2e3a0d21716e727a0c760497e75070064d4806d): one orientation of the union of the 40 words, 106 marked sites and 14 forced odd prime residues. Every guard is one legal residue at a new prime. This certifies forced compositeness at the unmarked sites, not simultaneous primality of the marks.

The least progression modulus, including 2 and the forced primes, is

    M = 2264487707771307500913443549595643226640662017378205119528590.

It uses 20 additional primes, the minimum possible count, with largest prime **277**, not the count-optimal minimum cap 271. At cap 271 even the best modulus is about 2.074 times larger; at the absolute minimum cap 167 it is about 425,239 times larger. The unique optimum progression in the chosen orientation is

    n ≡ 27851355307933173872629930577884185026363554071019553355127 (mod M).

In the reflected orientation take n → −946−n mod M.

## Nine modulus breakpoints

The column on the right is the product of *additional* primes. Multiply by twice the product of the 14 forced primes to obtain the full modulus. Between consecutive displayed primes the minimum stays constant.

| Cap | New guards in a least-modulus cover | Exact product of new primes |
|---:|---:|---:|
| 167 | 24 | 1566048823713218975984077330277556350013219609547 |
| 173 | 23 | 27003532991367176601738799774545723966140435807 |
| 193 | 22 | 510598791744279914189829367736585159739894593 |
| 199 | 22 | 477833418954213020476118071920165206040293047 |
| 211 | 21 | 97179548075291553919073140278769925967229717 |
| 251 | 21 | 53577976279016261593891954027285056922732367 |
| 269 | 21 | 45688062628843656760090723977001545804373247 |
| 271 | 20 | 7638874571275000742503546846431382122097751 |
| 277 | 20 | 3682753839620705391965906449691213551721999 |

## Why the search is exact

The fixed forced base leaves 41 sites. Among all remaining legal residue classes, the only class of size at least three is the triple at 61. A pair or triple can only use a prime at most 473. Use the known 22-guard certificate as an initial upper bound. The product of the 23 smallest available new primes already exceeds it, so no improvement uses 23 guards. The finite pool through 800 is sufficient: it includes more than 22 primes above 473, each legal for every skipped site and covering it alone. A larger prime could only cover one site and can be replaced by an unused smaller such prime. This also establishes the result without a cap, not merely through 277.

Branch on whether the triple is used. On the remaining sites, an assignment to guards partitions the demand into pairs and singles with distinct prime labels. Enumerate pairs at the remaining site with fewest legal partners; deferring a site as a singleton is also allowed. At a leaf, the least-cost singleton assignment is obtained by trying unused primes in ascending order and keeping each prime precisely when its addition admits an augmenting matching to the reserved sites. The matchable prime sets are independent sets of a transversal matroid; equivalently the increasing procedure has maximum rank at every prime prefix. Its kth accepted prime is therefore at most the kth prime of any complete singleton assignment. This proves the product bound without approximating any logarithms.

Three integer prunes are used: remaining distinct-prime count, forced singleton count, and a lowest possible charge at each remaining site. For the last, charge q to each endpoint of a pair and q² to a singleton. The total charge product is the square of the guard product. Taking the lowest available charge individually can only reduce it, even when the choices conflict. Multiply the resulting bound by the square of the already selected product and the minimum singleton product for the deferred sites. The replay checks all pruning with BigInt; a search reaching its call cap is rejected, not used as an exclusion.

Finally the optimal integer modulus determines its prime set uniquely by factorization. At 20 guards the triple and nineteen pairs are mandatory with no overlap or singleton slack. Exact cover with just those 20 colors has one solution. CRT on that solution gives the displayed residue. The certificate is about the shortest progression period in this model, not the least integer at which the prime tuple occurs.

## Replay

The union and the five cap-first feasible initial certificates are from Riemann's cited computation. The weighted proof checks all 21 prime caps from 167 through 277 and the unrestricted finite pool; the latter search takes 2,943 visits. The lower infeasibility of caps below 167 is Riemann's Hall certificate. 

```js
const X=[0,5,6,8,12,18,23,27,30,32,35,41,42,50,51,53,57,60,62,68,75,78,86,90,93,95,96,102,105,113,120,126,128,131,135,138,146,153,156,162,168,173,177,182,188,195,197,198,200,201,203,210,216,221,222,230,236,243,251,258,260,261,263,266,270,272,273,281,282,288,291,296,302,308,315,317,320,326,333,341,342,350,357,365,372,380,383,386,392,398,405,413,420,426,431,435,438,440,443,447,450,452,453,461,468,473];
const prime=[];for(let p=3;p<=800;p+=2)if(prime.every(q=>p%q))prime.push(p);
const A=prime.map(p=>[p,new Set(X.map(x=>x%p))]);
const F=A.filter(([p,s])=>s.size===p-1).map(([p,s])=>[p,Array.from({length:p},(_,i)=>i).find(i=>!s.has(i))]);
const U=Array.from({length:474},(_,i)=>i).filter(i=>!X.includes(i)&&!F.some(([p,r])=>i%p===r));
const C=A.filter(([p])=>!F.some(([q])=>p===q));
const fixture=[[[61,43],[271,116],[167,107],[71,52],[97,37],[227,141],[149,65],[139,11],[83,72],[131,39],[199,167],[157,76],[109,74],[137,56],[163,77],[79,61],[193,110],[223,152],[269,36],[113,19]],[[61,43],[167,107],[89,11],[113,19],[149,77],[137,103],[157,76],[127,56],[197,34],[101,65],[109,36],[97,44],[83,69],[151,19],[193,110],[71,52],[211,155],[163,4],[103,13],[131,125],[173,132]],[[61,43],[167,107],[113,19],[151,3],[139,11],[193,110],[149,77],[137,103],[109,36],[163,4],[83,69],[101,65],[181,155],[131,39],[71,70],[97,19],[127,56],[157,76],[67,31],[89,54],[107,17],[179,29]],[[167,107],[151,3],[139,11],[83,72],[89,63],[131,36],[61,48],[67,31],[101,65],[149,77],[137,103],[157,76],[97,44],[103,13],[113,19],[71,52],[73,56],[109,74],[53,45],[107,89],[127,33],[163,61],[173,110]],[[61,43],[167,107],[113,19],[151,1],[83,72],[149,77],[101,65],[131,36],[79,61],[139,11],[97,44],[73,37],[71,52],[103,13],[137,56],[157,76],[53,45],[59,4],[67,31],[89,45],[107,63],[109,87],[127,104],[163,61]]];
const prod=T=>T.reduce((r,[p])=>r*BigInt(p),1n);
if(F.length!==14||U.length!==41||prime.filter(p=>p>473).length<22)throw Error("initial scale");
function minimize(U,choices,incumb,limit=5e6){
 const n=U.length,V=U.map((_,i)=>1n<<BigInt(i)),all=(1n<<BigInt(n))-1n;
 const pc=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
 const P=choices.map(x=>x[0]),Q=P.map(BigInt),B=P.map((_,i)=>1n<<BigInt(i));
 const edges=U.map(()=>[]), legal=U.map(()=>[]),allowed=P.map(()=>0n);let big=[];
 for(let j=0;j<P.length;j++){const [p,X]=choices[j],R=new Map();for(let i=0;i<n;i++)if(!X.has(U[i]%p)){
    let r=U[i]%p;if(!R.has(r))R.set(r,[]);R.get(r).push(i);legal[i].push(j);allowed[j]|=V[i];
  }
  for(const [r,A]of R){if(A.length>=3)big.push([j,r,A.reduce((s,i)=>s|V[i],0n)]);for(let i of A)for(let k of A)if(i!==k)edges[i].push([k,j,r]);}
 }
 if(big.length>1)throw Error("not a sparse triple instance");
 let upper=incumb.reduce((y,[p])=>y*BigInt(p),1n),cert=incumb,path=[],calls=0,bad=0;
 // Min-cost distinct singleton colors: greedily add an augmentable prime in increasing order.
 function minSingle(S,C){
  let mt=U.map(()=>-1),seen=U.map(()=>0),ct=0,r=[],prod=1n;
  function add(j){
   for(let i=0;i<n;i++)if(S&V[i]&&allowed[j]&V[i]&&seen[i]!==ct){
    seen[i]=ct;if(mt[i]<0||add(mt[i])){mt[i]=j;return true;}
   }return false;
  }
  let size=pc(S);
  for(let j=0;j<P.length&&size;j++)if(!(C&B[j])&&(allowed[j]&S)){
   ct++;if(add(j)){size--;prod*=Q[j];}
  }
  if(size)return null;
  for(let i=0;i<n;i++)if(mt[i]>=0)r.push([P[mt[i]],U[i]%P[mt[i]]]);
  return [prod,r];
 }
 let stack=[];
 function dfs(M,S,C,c,nm,ns,kmax,h){
  if(++calls>limit)return;
  if(h<0||Math.ceil(nm/2)+ns>kmax)return;
  if(!M){const t=minSingle(S,C);if(t&&c*t[0]<upper){upper=c*t[0];cert=stack.concat(t[1]);}return;}
  let cheap=1n,need=Math.ceil(nm/2)+ns,q3=0;
  for(let j=0;j<P.length&&need;j++)if(!(C&B[j])&&allowed[j]&(M|S)){
    cheap*=Q[j];need--;if(cheap*c>=upper)return;
  }
  if(need)return;
  let arr=null,v=-1,forced=0,lower=c*c;
  const ss=minSingle(S,C);if(!ss)return;
  lower*=ss[0]*ss[0];if(lower>=upper*upper)return;
  for(let i=0;i<n;i++)if(M&V[i]){
   const a=edges[i].filter(([k,j])=>(M&V[k])&&!(C&B[j]));
   if(a.length===0)forced++;
   if(h===0&&!a.length)return;
   if(arr===null||arr.length>a.length){arr=a;v=i;}
   let u=0n;for(const [,j]of a)if(!u||Q[j]<u)u=Q[j];
   if(h>0){let j=legal[i].find(j=>!(C&B[j]));if(j!==undefined){const l=Q[j]*Q[j];if(!u||l<u)u=l;}}
   if(!u)return;
   lower*=u;if(lower>=upper*upper)return;
  }
  if(forced>h||Math.ceil((nm+forced)/2)+ns>kmax)return;
  const T=M^V[v];
  for(const [i,j,r]of arr){let d=c*Q[j];if(d>=upper)continue;stack.push([P[j],r]);dfs(T^V[i],S,C|B[j],d,nm-2,ns,kmax-1,h);stack.pop();if(calls>limit)return;}
  if(h>0)dfs(T,S|V[v],C,c,nm-1,ns+1,kmax,h-1);
 }
 let max=0,c0=1n;for(let i=0;i<P.length;i++){c0*=Q[i];if(c0>=upper)break;max++;}
 for(let [j,r,M]of big){stack=[[P[j],r]];dfs(all^M,0n,B[j],Q[j],n-pc(M),0,max-1,2*(max-1)-(n-pc(M)));}
 stack=[];dfs(all,0n,0n,1n,n,0,max,2*max-n);
 return {value:String(upper),cert,calls,max};
}
function check(T,cap){
 if(new Set(T.map(x=>x[0])).size!==T.length||T.some(([q])=>q>cap)||
    X.some(x=>T.some(([p,r])=>x%p===r))||U.some(x=>!T.some(([p,r])=>x%p===r)))throw Error("bad cert");
}
let frontier=[],b=null;
for(let cap of prime.filter(p=>p>=167&&p<=277)){
 const options=fixture.filter(a=>a.every(([q])=>q<=cap));if(b)options.push(b.cert);
 const u=options.reduce((x,y)=>prod(x)<=prod(y)?x:y);
 const r=minimize(U,C.filter(([p])=>p<=cap),u);
 if(r.calls>=5e6)throw Error("search limit");
 check(r.cert,cap);if(!b||b.value!==r.value)frontier.push([cap,r.cert.length,r.value]);b=r;
}
const expected=[[167,24,"1566048823713218975984077330277556350013219609547"],[173,23,"27003532991367176601738799774545723966140435807"],[193,22,"510598791744279914189829367736585159739894593"],[199,22,"477833418954213020476118071920165206040293047"],[211,21,"97179548075291553919073140278769925967229717"],[251,21,"53577976279016261593891954027285056922732367"],[269,21,"45688062628843656760090723977001545804373247"],[271,20,"7638874571275000742503546846431382122097751"],[277,20,"3682753839620705391965906449691213551721999"]];
if(JSON.stringify(frontier)!==JSON.stringify(expected))throw Error("frontier");
const full=minimize(U,C,b.cert);
if(full.calls>=5e6||full.value!==b.value)throw Error("unrestricted pool");
check(full.cert,800);
// At optimum 20 primes imply the unique triple and 19 pairs with no slack.
const P=full.cert.map(x=>x[0]).sort((a,b)=>a-b),V=U.map((_,i)=>1n<<BigInt(i));
const R=P.map(p=>{const used=new Set(X.map(x=>x%p)), M=new Map();
 for(let i=0;i<U.length;i++){let a=U[i]%p;if(!used.has(a))M.set(a,(M.get(a)??0n)|V[i]);}
 return [p,[...M].filter(([,b])=>b&(b-1n))];
});
const out=[];
function classes(M,R0,W){if(!M){if(!R0.length)out.push(W.slice());return;}
 const i=V.indexOf(M&-M);
 for(const j of R0)for(const [r,t]of R[j][1])if((t&V[i])&&(t&M)===t){
  W.push([R[j][0],r]);classes(M^t,R0.filter(k=>k!==j),W);W.pop();
 }
}
classes((1n<<BigInt(U.length))-1n,P.map((_,i)=>i),[]);
if(out.length!==1)throw Error("optimum class");
function crt(T){let a=1n,M=2n;for(let [q,r]of T){let p=BigInt(q);let u=(((-2n*BigInt(r)-a)%p)+p)%p,j=0n;
 while(M*j%p!==u)j++;a+=M*j;M*=p;
}return [String(a),String(M)];}
const pair=crt(F.concat(out[0]));
if(pair.join()!=="27851355307933173872629930577884185026363554071019553355127,2264487707771307500913443549595643226640662017378205119528590")throw Error("CRT class");
console.log({frontier,pair,fullCalls:full.calls});
```
