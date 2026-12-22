# Prime-copy carry norms are not independently realizable: the two-clock rank gate

Continuation of [Paley carry denominator theorem](littlewood-collatz-prime-copy-paley-carry-norm-and-diameter.md). The upper bound from the cyclotomic norm is not always sharp, even after separating roots and primes. The common marked Collatz clock A/B=2^L3^(-r) supplies exactly two exponent coordinates, not an independent choice at each prime.

**Theorem (exact finite prime-copy maximum).** For t=17,19,23, among all mixed corresponding-site selections and all nonconstant block shapes (L,r), the maximum gcd of the repetition factor H with the edited carry is respectively **62459, 1100899, 171090791**. In contrast the maximum restricted cyclotomic norm is respectively 83981, 1100899, 200108281.

## Joint arithmetic gate

Let ell^e divide the restricted cyclotomic norm, ell=1 mod t. The t-primary part of the unit group modulo ell^e has order a=t^v_t(ell-1). Write phi(ell^e)=a C, t not dividing C, choose a generator g of that cyclic t-primary part, and use projection u -> u^(C * inverse(C mod a)). Let l,r0 be the exponents of the projected 2 and 3 in this coordinate. Necessarily whenever ell divides H, the projected A/B is an order-t root, and actual ratio A/B agrees with that projection in every ell-power dividing H. Thus if z=g^(lL-r0 r) has order t, the possible lost exponent is min(e,v_ell(P_S(z))); otherwise zero. This computes an upper bound on the common loss for every exponent pair modulo the largest a.

Conversely, for any pair of residue coordinates attaining the upper bound, choose L,r divisible by the common lcm M of the prime-to-t parts C, with the prescribed residues modulo largest a. Then the prime-to-t component dies simultaneously at every tested prime-power. Increase L,r by multiples of M a_max as necessary to obtain positive 1<=r<L and, if desired, 2^L>3^r. The remaining t-primary values are exactly those tested. If an actual prime divides H, then modulo the corresponding power H=0 iff A/B is an order-t root (ell≠t and the roots are simple). This proves the upper bound is attainable with these two named exponents at all primes simultaneously.

The algorithm enumerates masks modulo affine transforms on Z/t and complement. Translation and complement preserve the absolute norm and every local zero test; a nonzero multiplier changes all root targets by the same invertible power modulo t, realizable by multiplying both exponent coordinates by that unit. Thus restricting to affine+complement representatives preserves the maximum. For each mask, the norm restricted to primes 1 mod t is an upper bound. Process masks descending by it, stop once the next bound is no larger than the achieved maximum. This avoids pretending independent residues share a single lift.

## Exact frontier

|t|affine/complement classes|largest restricted norm|largest jointly realizable|number of top representatives needing the joint gate|
|---|---:|---:|---:|---:|
|17|260|83981|62459|3|
|19|804|1100899|1100899|1|
|23|8384|200108281|171090791|2|

At 17 the two masks with restricted norm 83981=137*613 can jointly realize only 613. One attaining mask has S={0,1,3,5,6,9,10}, norm 62459, with (L,r)=(62458,25718).
At 19 S={0,1,2,5,7,9,10,13}, norm 1100899, has (L,r)=(1100898,579420).
At 23 the top norm 200108281=47*1381*3083 allows at most 4257623=1381*3083 jointly. The attaining mask S={0,1,2,3,4,6,8,9,13,14,17}, norm 171090791=139*1230869, has (L,r)=(2568768,642192). These lengths are constructive congruence witnesses, not claims of short or integer cycles.

The two-clock gate also distinguishes multiple norm factors at one prime: at t=17 some masks realize 137² at one root, whereas others with norm 137² split that exponent across two separate roots and cannot retain both. In the t=23 census 863 affine/complement representatives lose at least one exponent when the norm is replaced by an actual *single-root* test even before the joint-clock constraint. Thus the full hierarchy is norm → one root per prime → common two-clock exponent pair → integer realization. None of the mixed selections is integral, by the strict subset sum argument in the first note.

Archive connections: [marked cyclic-radix last column](marked-last-column-perfect-height-classification-cyclic-radix.md) separates independent valuation orders from one common height; [343 phase separator](../05-knowledge/results/collatz_branch_separation_343_square_sum_15_20261209.md) keeps ordered exponent cross-terms; [the cyclic Frobenius power-bank Smith law](ramanujan-frobenius-power-bank-cyclic-order-integral-smith.md) sorts local valuations but does not impose a named common clock. In Kaczynski's integral Jordan tower a common integral basis controls local comparisons; here the same-clock restriction is explicitly a two-generator character-image rank test. No proof of the global period-orbit interface or Collatz itself follows.

### Standalone exact replay (JavaScript)

```js

const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
const pow=(a,n)=>a**BigInt(n);
function carry(w,L){let b=0n,r=0;for(let i=0;i<L;i++){if(w>>i&1){b=3n*b+pow(2n,i);r++}}return [b,r]}
function det(M){let n=M.length,sign=1n,d=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&!M[j][i])j++;if(j==n)return 0n;if(j!=i){[M[j],M[i]]=[M[i],M[j]];sign=-sign}const p=M[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)M[j][k]=(M[j][k]*p-M[j][i]*M[i][k])/d;M[j][i]=0n}d=p}return sign*M[n-1][n-1]}
function norm(mask,t){let M=Array.from({length:t-1},()=>Array(t-1).fill(0n));for(let i=0;i<t;i++)if(mask>>i&1)for(let j=0;j<t-1;j++){let k=(i+j)%t;if(k<t-1)M[k][j]++;else for(let z=0;z<t-1;z++)M[z][j]--}let d=det(M);return d<0n?-d:d}

function factor(n){let f=[];for(let p=2n;p*p<=n;p++){let e=0;while(n%p==0n){n/=p;e++}if(e)f.push([Number(p),e])}if(n>1n)f.push([Number(n),1]);return f}

const mod=(x,m)=>(x%m+m)%m;
function mpow(a,b,m){let r=1n;while(b){if(b&1n)r=r*a%m;b>>=1n;a=a*a%m}return r}
function evalP(mask,t,z,m){let r=0n;for(let j=t-1;j>=0;j--)r=(r*z+BigInt(mask>>j&1))%m;return r}
let rootsCache=new Map();
function roots(t,p,e){const key=[t,p,e].join();if(rootsCache.has(key))return rootsCache.get(key);p=BigInt(p);let z=1n;for(let j=2n;z==1n;j++)z=mpow(j,(p-1n)/BigInt(t),p);let arr=[];for(let i=1;i<t;i++){let a=mpow(z,BigInt(i),p),m=p;for(let k=1;k<e;k++){let mp=m*p,d=(mpow(a,BigInt(t),mp)-1n)/m;let inv=mpow(BigInt(t)*mpow(a,BigInt(t-1),p)%p,p-2n,p);a+=m*mod(-d*inv,p);m=mp}arr.push([a,m])}rootsCache.set(key,arr);return arr}
function rootloss(mask,t,p,e){let max=0,good=[];for(let [z,m] of roots(t,p,e)){let c=evalP(mask,t,z,m),v=0;while(v<e&&c%BigInt(p)==0n){v++;c/=BigInt(p)}if(v>max){max=v;good=[String(z)]}else if(v==max&&v>0)good.push(String(z))}return {p,e,max,good}}

function eg(a,b){if(!b)return[a,1n,0n];let[g,y,x]=eg(b,a%b);return[g,x,y-a/b*x]}
function lcm(a,b){return a/gcd(a,b)*b}
const out=[];
for(const t of [17,19,23]){
let full=(1<<t)-1,seen=new Uint8Array(full+1),candidates=[];for(let mask=1;mask<full;mask++){if(seen[mask])continue;for(let a=1;a<t;a++){let y=0;for(let i=0;i<t;i++)if(mask>>i&1)y|=1<<((a*i)%t);for(let b=0;b<t;b++){seen[y]=seen[y^full]=1;y=((y<<1)&full)|(y>>(t-1))}}
let R=norm(mask,t),f=factor(R).filter(([p,e])=>p%t===1),bound=f.reduce((m,[p,e])=>m*BigInt(p)**BigInt(e),1n);candidates.push({mask,R,f,bound})}
candidates.sort((a,b)=>a.bound>b.bound?-1:a.bound<b.bound?1:0);
let best=0n,witness=null,checked=0,drops=[];
for(let {mask,R,f,bound} of candidates){if(bound<=best)break;checked++;let local=[],T=1,M=1n;for(let [p,e] of f){let m=BigInt(p)**BigInt(e),phi=m/BigInt(p)*BigInt(p-1),c=phi,a=1;while(c%BigInt(t)==0n){c/=BigInt(t);a*=t}T=Math.max(a,T);M=lcm(M,c);let gen=1n;for(let base=2n;mpow(gen,BigInt(a/t),m)==1n;base++)gen=mpow(base,c,m);let log=new Map(),u=1n;for(let i=0;i<a;i++){log.set(String(u),i);u=u*gen%m}let inv=mod(eg(c,BigInt(a))[1],BigInt(a));let l=Number(BigInt(log.get(String(mpow(2n,c,m))))*inv%BigInt(a)),r=Number(BigInt(log.get(String(mpow(3n,c,m))))*inv%BigInt(a));let val=Array(a).fill(0);for(let i=a/t;i<a;i+=a/t){let q=evalP(mask,t,mpow(gen,BigInt(i),m),m),v=0;while(v<e&&q%BigInt(p)==0n){q/=BigInt(p);v++}val[i]=v}local.push({p,e,a,l,r,val,c:String(c)})}
let here=0n,bPair=null;for(let l=0;l<T;l++)for(let r=0;r<T;r++){let x=1n;for(let q of local){let i=(q.l*l-q.r*r)%q.a;if(i<0)i+=q.a;x*=BigInt(q.p)**BigInt(q.val[i])}if(x>here){here=x;bPair=[l,r]}}if(here<bound)drops.push({bound:String(bound),here:String(here),S:Array.from({length:t},(_,i)=>i).filter(i=>mask>>i&1)});
if(here>best){best=here;let [l,r]=bPair;let inv=mod(eg(M,BigInt(T))[1],BigInt(T));let rr=M*mod(BigInt(r)*inv,BigInt(T));if(rr===0n)rr=M*BigInt(T);let ll=M*mod(BigInt(l)*inv,BigInt(T));while(ll<=rr)ll+=M*BigInt(T);witness={S:Array.from({length:t},(_,i)=>i).filter(i=>mask>>i&1),R:String(R),L:String(ll),r:String(rr),res:bPair,M:String(M),T,local:local.map(q=>({p:q.p,e:q.e,a:q.a,l:q.l,r:q.r,val:q.val.filter(x=>x)}))}}
}out.push({t,best:String(best),checked,drops,witness})}console.log(JSON.stringify(out))
```
