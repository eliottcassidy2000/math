# The periodic hub chamber law at arbitrary composite precision

The [fixed-cofactor law](https://github.com/eliottcassidy2000/math/blob/f3c019ad7441be8acb544064815415938b9e9cac/research/hardy-gilbreath-periodic-hub-fixed-composite-cofactor-law.md) and [high prime-power law](https://github.com/eliottcassidy2000/math/blob/2165963d27a74176c887ad934623ec8f35214f77/research/littlewood-gilbreath-periodic-hub-composite-valuation-surcharge.md) specialize the same finite computation. Here is an exact rule for any factored period q, with mixtures of small and large valuations, including primes shared with the base chamber M=10010. It computes the chamber relaxation without scanning the unit classes modulo qM. The relaxation equals the attainable periodic rate once q is sufficiently large; it is a lower bound at short periods.

## One edge is one congruence ball, or none

Fix a base unit A modulo M. Each optional endpoint o has chamber coordinate b_o=A o mod M. Put d=o−o′ and c=b_o−b_o′ for a pair of distinct optional endpoints. Its physical slot equality is a d≡c mod qM. Since a≡A mod M this condition is automatic at primes dividing M but not q.

For each p^k∥q write s=v_p(M), h=k+s and u=min(v_p(d),h). If p^u does not divide c then this pair never locks in the p-component. Otherwise the allowed local a satisfy
```
a ≡ (c/p^u)(d/p^u)^(−1) mod p^(h−u).
```
When h=u the condition is vacuous without taking an inverse. Intersect this congruence with the root set of units a mod p^h satisfying a≡A mod p^s. The result is empty, the whole root, or one residue ball strictly inside the root.

Residue balls for a single prime are nested or disjoint. Merge identical balls, keeping the identities of all optional pairs they certify. For each ball subtract the sizes of its maximal proper child balls. A residue in the remaining cell passes exactly the pair tests on that ball and its ancestors. The whole root has size φ(p^k) if s=0, or p^k if s>0. Every proper accepted ball of depth j has size p^(h−j). Thus there are at most E+1 distinct local cells for E optional pairs, even when p^h is astronomical.

Combine the local tables by multiplying multiplicities and *intersecting the named pair masks*. CRT gives exact independence of the local roots; it does not give independence of edges. For each resulting mask use the connected components as shared slots. In fact the masks with positive multiplicity are equivalence relations, including reflexivity implicitly. A gap still needs one letter avoiding the *entire collection of endpoints in each component*. This last common-letter test cannot be replaced by checking optional endpoints individually.

## Relaxation versus one physical period

For each mask, compute the largest clearable gap g in the usual chamber geometry. Use that mask's multiplicity to average M/g over the base units and their lifts: the normalization is φ(qM). This is a lower bound on the best periodic rate because each physical block's gap is at most its class-wise optimum. The same argument as the [prime-period proof](https://github.com/eliottcassidy2000/math/blob/bc0af7b25b06e3f7e9c8e2e31472ef97bfb56ab7/research/littlewood-gilbreath-periodic-hub-exact-dilation-price.md) does not require q prime. For an alphabet of size r and at most R optional endpoints, each class has at least q/(R²+1) disjoint translates of any chosen realizing pattern. Independent letters realize at least one such translate in all classes with positive probability whenever
```
q r^(−R)/(R²+1) > log(qM).
```
The gap average then equals the optimum over actual q-slot blocks. This sufficient condition is not a claim about the least onset. The rate of a fixed block uses the prime number theorem in fixed progressions at modulus qM (the run length goes to infinity first). Admissible endpoints are not actual consecutive-prime runs.

The algorithm conditions on the *named edge* before taking its p-adic marginal, as in the [periodic valuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/aff1c7008affe7ec5c7a7035ace2c131799eef97/abstract-concepts/periodic-slot-collision-valuation-filtration.md). It also supplies a special case of the two-prime problem in the [archived laminar congruence sieve](https://github.com/eliottcassidy2000/math/blob/8f9a1b5e94752c77317aba8ac497d05f599ae4ce/05-knowledge/results/erdos25_laminar_core_erdos_20261210.md): CRT is applied to complete named masks of each laminar component, not to a product of marginal pass rates. It is not a solution to Erdős #25.

## Exact replay

The following replay checks equality of the entire lock-mask distribution against direct scanning. The synthetic check covers 179 base-unit/period pairs. The real-hub check covers 126 such pairs with all 77 optional offsets, mixed valuations, and shared base primes; for this check first generate the offset array O through the definition of O in the [standalone word replay](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md). The implementation uses ordinary exact JS integers for the small moduli here and BigInt for masks and multiplicities; the formula itself has no JS precision restriction.

```js

const vp=(a,p)=>{if(!a)return Infinity;let v=0;while(a%p===0){a/=p;v++}return v};
const mod=(a,n)=>(a%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function inv(a,n){let x=1,y=0,b=n;while(b){let q=Math.trunc(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a===-1)x=-x;else if(a!==1)throw Error("not invertible");return mod(x,n)}
function lift(p,k,s,A,pairs){
 const N=p**(k+s), root={d:s,r:mod(A,p**s),mask:0n,K:[]}, C=new Map();
 const cnt=d=>d===0?N-N/p:p**(k+s-d);
 for(let i=0;i<pairs.length;i++){
  let [b,c]=pairs[i],u=Math.min(vp(b,p),k+s);
  if(c%p**u)continue;
  let d=k+s-u,r=d?mod((c/p**u)*inv(b/p**u,p**d),p**d):0;
  if(d&&r%p===0)continue;
  if(mod(r-root.r,p**Math.min(d,s)))continue;
  const bit=1n<<BigInt(i);
  if(d<=s){root.mask|=bit;continue;}
  const key=d+':'+r;
  if(!C.has(key))C.set(key,{d,r,mask:0n,K:[]});
  C.get(key).mask|=bit;
 }
 const ord=[root,...[...C.values()].sort((a,b)=>a.d-b.d)];
 for(let i=1;i<ord.length;i++){
  const z=ord[i];let j=i-1;while(mod(z.r-ord[j].r,p**ord[j].d))j--;
  ord[j].K.push(z);
 }
 const dist=new Map();
 function walk(z,m){m|=z.mask;let w=cnt(z.d)-z.K.reduce((t,q)=>t+cnt(q.d),0);if(w)dist.set(m,(dist.get(m)??0n)+BigInt(w));for(const q of z.K)walk(q,m)}
 walk(root,0n);return dist;
}
function histogram(M,q,A,pairs){
 let n=q,H=new Map([[(1n<<BigInt(pairs.length))-1n,1n]]);
 for(let p=2;p<=n;p++)if(n%p===0){let k=vp(n,p);n/=p**k;const L=lift(p,k,vp(M,p),A,pairs),G=new Map();for(const [e,u] of H)for(const [f,v] of L)G.set(e&f,(G.get(e&f)??0n)+u*v);H=G;}
 return H;
}
function brute(M,q,A,pairs){const H=new Map();for(let a=A;a<q*M;a+=M)if(gcd(a,q*M)===1){let m=0n;for(let i=0;i<pairs.length;i++){const [d,e]=pairs[i];if(mod(a*d-e,q*M)===0)m|=1n<<BigInt(i);}H.set(m,(H.get(m)??0n)+1n);}return H;}
const B=O[0].filter(o=>O.every(w=>w.includes(o)));
const U=[...new Set(O.flat())].filter(o=>!B.includes(o)).map(x=>x/6);
const M=10010;let checks=0;
for(const q of [1,2,3,4,6,8,9,10,12,15,24,27,45,64,81,96,125,231,500,840,3125])for(const A of [1,19,23,73,659,7757]){
 const P=U.flatMap((u,i)=>U.slice(i+1).map(v=>[u-v,mod(A*u,M)-mod(A*v,M)]));
 const a=histogram(M,q,A,P),b=brute(M,q,A,P);
 if(a.size!==b.size||[...a].some(([m,n])=>b.get(m)!==n))throw Error([M,q,A]);
 checks++;
}
if(checks!==126)throw Error(checks);

```

## A short-period counterexample to attainment

At q=2 on the fixed alphabet {0,107}, there are only three blocks up to rotation. In the table, a is an inverse-prime unit modulo 20020. Each displayed unit already makes the row's physical block fall short of its per-class chamber optimum.

| Block | Unit a | Chamber optimum | Block gap | Number of units with a strict shortfall |
|---|---:|---:|---:|---:|
| 0,0 | 9 | 297 | 268 | 3536 |
| 0,107 | 27 | 320 | 284 | 1198 |
| 107,107 | 17 | 351 | 200 | 3398 |

Thus weighting by all the exact local masks still does not produce an attainable rate at this period. The replay below follows the same word generation through O and is run in a separate scope from the preceding replay.

```js
const M=10010,q=2,Q=20020,X=[O[0],O[107]].map(w=>w.map(o=>o/6)),D=X[0].filter(o=>X[1].includes(o)),U=[...new Set(X.flat())].filter(o=>!D.includes(o));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const S=[[0,0],[0,1],[1,1]].map(P=>({P,mask:0,w:null,terms:0,z:0}));
for(let a=1;a<Q;a++)if(gcd(a,Q)===1){
 const A=a%M, B=D.map(o=>o===M?M:A*o%M).sort((x,y)=>x-y);
 const b=U.map(o=>A*o%M);
 const gaps=B.slice(1).map((y,i)=>[B[i],y,[]]);
 U.forEach((o,i)=>{const g=gaps.find(([x,y])=>x<b[i]&&b[i]<y);g[2].push([b[i], ((a*o-b[i])/M)%2,X[0].includes(o)?2:1]);});
 let g=0;
 for(const [lo,hi,pts] of gaps){if(hi-lo<=g)continue;const z=[[lo,0,3],...pts.sort((p,q)=>p[0]-q[0]),[hi,0,3]];for(let i=0;i<z.length-1;i++){
 let m=[3,3];for(let j=i+1;j<z.length;j++){if(j>i+1){const [_,p,b]=z[j-1];m[p]&=b;if(!m[p])break}g=Math.max(g,z[j][0]-z[i][0]);}}}
 for(const s of S){const R=[0,Q,...s.P.flatMap((j,k)=>X[j].map(o=>a*(o+k*M)%Q))].sort((x,y)=>x-y);let h=0;for(let i=1;i<R.length;i++)h=Math.max(h,R[i]-R[i-1]);s.z+=M/h;
 if(h<g){s.terms++;if(!s.w)s.w=[a,g,h];} }
}
if(JSON.stringify(S.map(s=>[s.w,s.terms]))!== '[[[9,297,268],3536],[[27,320,284],1198],[[17,351,200],3398]]')throw Error("short period");

```
