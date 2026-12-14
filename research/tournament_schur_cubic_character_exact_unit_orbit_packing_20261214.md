# Cubic characters classify perfect Schur packings of unit doubling orbits

Let d>1 be odd and coprime to 3, and put Q_d=(Z/d)^*/⟨2⟩. A Schur triple consists of three distinct orbit classes admitting unit representatives A+B=C modulo d. **Q_d has a perfect Schur packing if and only if 3 divides |Q_d|.** Equivalently, some prime p|d is 1 mod 3 with 2 a cube modulo p, or at least two distinct primes dividing d are 1 mod 3. Exponents of prime powers do not enter the test.

The [mixed-fiber lift](https://github.com/eliottcassidy2000/math/commit/1ab02759b9397772385581746e1c7b3b43b4c429) starts with a packing at a prime. The [six-class packet](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) and [mixed cube-root construction](https://github.com/eliottcassidy2000/math/commit/091c29fd9ec6207a6bf38ce9dc0990116e20bf13) start with a cube root outside the doubling subgroup. Here a cubic character suffices even when every cube root is already in that subgroup. For the route inference use the [archive short-hop dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/c3a0e9ba6f68d9a31243bb2f45e6ab35e79eef69).

## A diagonal cubic supplies all three colors

For p≡1 mod 3 and a noncube u, the projective curve uX³+u²Y³=Z³ is a smooth plane cubic by its partial derivatives. The [Hasse–Weil bound for smooth plane curves](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437A00000208) gives at least p+1−2√p>0 rational points. None has a zero coordinate: the two coefficients are noncubes, and Z=0 would make (X/Y)³=−u, also a noncube. Dividing by Z³ gives A+B=1 in the two nonidentity cubic classes. Swap A and B to reverse those classes. This does not presuppose a rational point to put the cubic in elliptic-curve form.

## The CRT seed and its exact kernel tiling

Divisibility by three is necessary by cardinality. If it holds, the finite abelian group Q_d has a nonzero character χ:Q_d→Z/3. Pull back to the unit group and write χ as a sum of local characters under CRT. The local character at p^e factors modulo p: the reduction kernel is a p-group and p≠3. A nontrivial local character is thus exactly a cubic character of a prime p≡1 mod 3. Conversely all such local characters are available before imposing χ(2)=0. If there are r such primes, the space of characters killing 2 has dimension r−ε, with ε=0 if they all kill 2 and ε=1 otherwise. This yields the prime test.

At every active prime choose A_p+B_p=1 where the local colors are +1 and −1 in either order. Lift A_p arbitrarily and use B_p=1−A_p on the prime-power level. At inactive primes use A_p=B_p=1/2. At the last active prime choose a sign that does not cancel the running color sum: +1 and −1 cannot both cancel it. CRT gives a single seed A+B=1 with colors α,−α,0 and α≠0. Multiplying the seed by one representative of each class of ker χ in Q_d covers each of the three χ-fibers once, hence tiles Q_d. The exclusion of 3|d is automatic when the doubling order is odd.

## Checked consequences

* p=919 has doubling order 153 and index 6; every cube root is already in ⟨2⟩. The seed is (15,905,1). Since v_919(2^153−1)=1, the order lifts by the usual odd-prime valuation step and the index remains 6 on all higher powers. At terminal gcd 919^t the [short-hop theorem](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) gives the exact count (m+1)/2−t for either hop cap. At 2143 the order is 51 and the index is 42, another case missed by the original cube-root packet.
* In d=553=7·79, the local indices are 2 and 2, but their orders 3 and 39 overlap, leaving a mixed index of 12. The seed (320,234,1) tiles those twelve unit orbits. For the full nonzero quotient, one must still check cross-stratum exchanges: the upper bound counts all sixteen odd orbits, not just the twelve mixed ones.
* At each g below, the full nonzero quotient has sixteen odd orbits (2+2+12). The five triples shown cover distinct orbits; thus the exact cap-three or cap-four count is (m+1)/2−3. Restricting to same-stratum triples would give only four gains.

| g | Schur triples (first two entries sum to third) |
|---|---|
| 553 | (1,5,6), (7,18,25), (15,27,42), (17,45,62), (29,316,345) |
| 721 | (1,6,7), (9,13,22), (21,33,54), (29,74,103), (39,118,157) |
| 1393 | (1,5,6), (7,11,18), (13,21,34), (19,62,81), (39,1194,1233) |

These examples and the general unit-stratum criterion do not assert an unrestricted cross-stratum theorem or an absolute shtuka.

## Replay
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,k,p){let r=1;for(;k;k>>=1,a=a*a%p)if(k&1)r=r*a%p;return r}
function factors(d){const L=[];for(let p=2;p*p<=d;p++)if(d%p===0){let q=1;while(d%p===0){d/=p;q*=p;}L.push([p,q]);}if(d>1)L.push([d,d]); return L}
function orbits(d,unit){const I=Array(d).fill(-1),R=[],L=[];for(let x=1;x<d;x++)if(I[x]<0&&(!unit||gcd(x,d)===1)){R.push(x);let y=x,n=0;do{I[y]=R.length-1;y=2*y%d;n++;}while(y!==x);L.push(n);}return {I,R,L}}
function crt(W,d){let L=[0,1];for(const [u,q] of W){let [x,b]=L;while(x%q!==u)x+=b;L=[x,b*q];}return L[0]%d;}
function tiling(d){
 const {I,R}=orbits(d,true);if(R.length%3)return null;
 if(d%3===0)throw Error("exceptional prime 3");
 const F=factors(d).map(([p,q])=>{
   let c=1;if(p%3===1){let a=2;while(pow(a,(p-1)/3,p)===1)a++;c=pow(a,(p-1)/3,p);}
   const ch=x=>c===1?0:[1,c,c*c%p].indexOf(pow(x%p,(p-1)/3,p));
   return {p,q,c,ch,exp:0};
 });
 const active=F.filter(f=>f.c!==1);
 const free=active.find(f=>f.ch(2)===0);
 if(free)free.exp=1;else{
   if(active.length<2)throw Error("no cubic quotient");
   active[0].exp=active[1].ch(2);active[1].exp=3-active[0].ch(2);
 }
 const act=F.filter(f=>f.exp);let e=0;const pieces=[];
 for(const f of F){
   const {q,p,ch,exp}=f;let a=(q+1)/2;
   if(exp){
     let s=1;if(f===act.at(-1)&&(e+exp)%3===0)s=2;
     for(a=2;a<p;a++)if(ch(a)===s&&ch((1-a+p)%p)===3-s)break;
     if(a===p)throw Error("empty cubic");e=(e+exp*s)%3;
   }
   pieces.push([a,q]);
 }
 const a=crt(pieces,d),b=(1-a+d)%d,T=[];
 for(const x of R)if(F.reduce((s,f)=>s+f.exp*f.ch(x),0)%3===0)T.push([x*a%d,x*b%d,x]);
 if(T.some(([x,y,z])=>(x+y-z+d)%d||[x,y,z].some(v=>gcd(v,d)!==1))||new Set(T.flat().map(x=>I[x])).size!==R.length || T.length*3!==R.length)throw Error(d);
 return {T,seed:[a,b,1],index:R.length};
}
let count=0,odd=0,mixed=[],oldBlind=[];
for(let d=3;d<=2501;d+=2){
 if(d%3===0)continue;const t=tiling(d);if(!t)continue;count++;
 const {L}=orbits(d,true);if(L[0]%2){
  odd++;
  const F=factors(d);if(F.length>1&&F.every(([p])=>orbits(p,true).R.length%3!==0))mixed.push([d,t.index,t.seed,L[0]]);
  if(F.length===1&&F[0][0]===d&&L[0]%3===0)oldBlind.push([d,L[0],t.index,t.seed]);
 }
}

function exactClock(g){
 const {I,R,L}=orbits(g,false),N=R.length;
 if(N>30||L.some(l=>l%2===0))throw Error(g);
 const edges=new Map();
 for(let a=1;a<g;a++)for(let b=a;b<g;b++){
  const c=(a+b)%g;if(!c||I[a]===I[b]||I[a]===I[c]||I[b]===I[c])continue;
  const s=(1<<I[a])|(1<<I[b])|(1<<I[c]);if(!edges.has(s))edges.set(s,[a,b,c]);
 }
 const base=[...edges.entries()],want=Math.floor(N/3);
 function walk(used,L){if(L.length===want)return L;for(const [s,e] of base)if(!(s&used)){const z=walk(used|s,[...L,e]);if(z)return z;}return null;}
 const out=walk(0,[]), ids=(out??[]).flat().map(x=>I[x]);
 if(ids.length!==3*want||new Set(ids).size!==ids.length)throw Error(g);
 return out;
}
if(count!==194||odd!==35)throw Error("tiling census");
if(orbits(919,true).L[0]!==153 || pow(2,153,919*919)===1)throw Error("order lift");
if(JSON.stringify(tiling(919).seed)!=="[15,905,1]")throw Error("919 seed");
for(const g of [553,721,1393]) {
 const {L}=orbits(g,false);
 if(L.length!==16||L.some(l=>!(l%2)))throw Error(g);
 console.log(g,exactClock(g));
}
```
