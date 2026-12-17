# All low-degree fair Pascal edits: matchings win, with an exact overlap law

This combines the [restricted disjoint-bank result](https://github.com/eliottcassidy2000/math/blob/193dd078c7f31efa32e6a2f314e8ba773507186a/research/gilbreath-fair-pascal-disjoint-two-bit-multi-edit-extreme.md) with the [one-edit Gaussian–Gumbel result](https://github.com/eliottcassidy2000/math/blob/a0de3a4caf75cc264c4766b004204867c7aaa283/research/gilbreath-fair-pascal-one-edit-gaussian-gumbel.md). We allow every bank of at most **m** raw flips at addresses of Hamming weight at most two, including overlaps and mixing degrees. One fair dyadic endpoint only; no statement for higher-weight edits, the Granville model or actual prime gaps.

## Result

Let N=2^k, let m≥1 be fixed as k→∞, put r=2m, and write S for the unedited signed sum. Let T₊ be the largest signed sum after an allowed bank and T₋ the largest *negative* signed sum. Set
```
mu = 2^(-m), sigma = sqrt(N(1-4^(-m))),
L = binom(k,2m) (2m-1)!!,   L P(Z>b)=1  (Z standard normal).
```
With probability tending to one, both extrema are attained by banks of exactly m disjoint two-bit addresses. For m≥2 we obtain
```
(S/sqrt(N), b[(T₊-mu*S)/sigma-b], b[(T₋+mu*S)/sigma-b])
   -> (Z, G₊, G₋),
```
with independent standard normal Z and standard Gumbels G₊,G₋. For m=1 this is the two-bit specialization of the cited one-edit limit. In particular the maximum absolute signed discrepancy has leading constant sqrt(4m(1−4^(−m))) on the sqrt(N log k) scale, and the maximum count discrepancy (relative to N/2) has half that constant. The signed sum after a bank and its change from the original have the same leading constant because S=O_P(sqrt(N)), but their Gaussian shifts are different.

## An exact graph calculation for two banks

The invertible binary Pascal transform makes the unedited signs ε(x) iid fair signs on the k-cube. Flipping an input address toggles precisely the output addresses containing it. If M is a matching bank then the sign change is g_M(x)=∏_{ij∈M}(1−2x_i x_j). In the basis χ_i=(−1)^x_i the individual factor is (1+χ_i+χ_j−χ_iχ_j)/2. Each coefficient of g_M on its 2m active digits therefore has magnitude 2^(−m), with sign (−1)^(number of edges of M contained in the Fourier support).

For two matchings M,M′ with s common digits let H=(M△M′) restricted to those digits, **including isolated shared digits**. Then the normalized centered correlation between their signed sums is exactly
```
rho(M,M′) = ( W_H - 1 ) / ( 4^m - 1 ),
W_H = Σ_(x on shared digits) (-1)^(Σ_(ij in H) x_i x_j).
```
Indeed only common Fourier supports can contribute, and the coefficient signs multiply to the symmetric-difference quadratic. Subtract the contribution of the empty support. Each component is an alternating path or even cycle. On a path with v vertices summing its last bit gives the recursion W(P_v)=2W(P_(v−2)), with initial values 1,2. On an even cycle with v vertices the quadratic is bilinear on its alternating shores, with matrix I plus a cyclic shift of rank v/2−1 over F₂. Hence the component factors are 2^ceil(v/2) for paths (including isolated vertices) and 2^(v/2+1) for even cycles. This shows exactly when the common-digit bound is strict: W_H=2^s iff H has no edges. For example, two different pairings of the same four digits have H=C₄ and correlation 7/15, not 1.

## Separation from every other low-degree bank

Any bank that is not m disjoint two-bit addresses depends on at most r−1 digits. There are O_m(k^(r−1)) such banks because the degree and number of monomials are fixed. For each, subtract its common term E_x[g] S; the residual is a sum of independent ε(x) with coefficient vector g−E_x[g], with subGaussian variance parameter N Var_x(g)≤N. A union bound shows their maximum absolute residual is below c sqrt(N log k) in probability for every c>sqrt(2(r−1)). For matchings the leading constant is sqrt(2r(1−2^(−r))); its square exceeds 2(r−1) because r<2^r. The common term is uniformly at most |S|, too small to close this gap. This also proves that enlarging from just quadratic to all degree ≤2 incurs **no asymptotic penalty**. Leading constants for arbitrary higher-degree banks are not identified here.

## Two extreme signs at the smaller scale

For each matching the centered normalized residual is a linear form in the nonzero Walsh modes of degree at most r; the zero mode is S/sqrt(N). That vector has identity covariance and polynomial dimension D=Σ_(j=0)^r binom(k,j). Its independent summands each have Euclidean norm sqrt(D/N). The [Bentkus convex-set bound](https://doi.org/10.1137/S0040585X97981123) gives error O(D^(7/4)/sqrt(N)) in joint convex-set probabilities. The joint CDF of the two maxima and the zero mode is such an intersection of half-spaces. It suffices to work in the Gaussian vector, where the zero mode is independent and two collections using disjoint base digits are independent.

Use the [Arratia–Goldstein–Gordon local-dependence bound](https://doi.org/10.1214/aop/1176991491) for the number of signed exceedances, at thresholds b+x/b and b+y/b. The expectations converge to exp(−x) and exp(−y) by Mills' ratio. Joining banks with shared digits gives the dependency graph; the sum of products of probabilities over its neighborhoods is O_m(k^(−1)). For 1≤s<r there are O_m(k^(2r−s)) ordered pairs sharing s digits, and
```
0 <= rho <= rho_s=(2^s-1)/(2^r-1),    2r*rho_s/(1+rho_s) < s
```
for r≥4. Indeed the equivalent inequality (2r−s)(2^s−1)<s(2^r−1) is strict already at r=s+1 except for s=1,r=2; the right-minus-left difference strictly increases as r increases for fixed s. For s=r and distinct banks the exact overlap formula gives rho≤1−delta_m for a positive delta_m. If u is the smaller moving threshold, the subGaussian bound on the sum of two Gaussian coordinates gives joint exceedance at most exp(−u²/(1+rho)), also for opposite signed thresholds using |rho|. Since u²=2r log k+O(log log k), all pair contributions tend to zero by a strict power of k. Identical banks cannot exceed opposite thresholds. The Poisson probability of no positive or negative exceedance is therefore exp(−exp(−x)−exp(−y))+o(1). This proves the claimed joint law and the sharp leading constant, and the separation step promotes the matching law to all low-degree banks.

## Structure ledger and exact replay

- [March tournament Fourier decomposition](https://github.com/eliottcassidy2000/math/blob/f6d2d50b056ac823df0c5f33cdb836cd38cba152/04-computation/degree4_proof_n7.py): distinguish a path term from a disjoint-pair term even in one Fourier degree. Here the physical edit graph is also a labeled tournament arc-toggle mask, but the random signals are cube signs, not tournament Hamilton paths.
- [March Delannoy cluster calculation](https://github.com/eliottcassidy2000/math/blob/c52c7c683a463023cea6da7030ed5f320d71c9c7/04-computation/gk_full_proof_s112.py): keep components as factors rather than just an edge count. Here a path and an alternating cycle indeed have different powers of two.
- [Two-sheet quadratic Frobenius comparison](https://github.com/eliottcassidy2000/math/blob/ebb6ce84947de6fee8af1ece1c73ca0fbfa3d4a4/05-knowledge/results/littlewood_quadratic_rank_four_normalization_forced_20261212.md): retain the graph comparison of two marked presentations, not just their individual quadratic ranks. The Walsh graph here is only a real covariance read; it does not imply a Frobenius descent.
- The atlas [quadratic Pascal mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) supplied the alternating-graph lens. The new invariant is a **pair's induced symmetric difference**, rather than the rank of a single bank. A genuine prime transfer still needs Walsh joint-tail information; local word-frequency checks do not give it.

The following verifies the exact overlap identity on 1,068 marked comparisons with m≤4 and the strict exponent inequality for 4≤r≤100. The asymptotic claims use the proof above.

```js
function* match(V){
 if(!V.length){yield [];return;}
 for(let i=1;i<V.length;i++)for(const R of match(V.filter((_,j)=>j!==0&&j!==i)))yield [[V[0],V[i]],...R];
}
const f=(M,x)=>M.reduce((a,[i,j])=>a*((x>>i&x>>j&1)?-1:1),1);
let n=0;
for(let m=1;m<=4;m++){
 const q=2*m,M=Array.from({length:m},(_,i)=>[2*i,2*i+1]);
 for(let s=0;s<=q;s++){
  const U=Array.from({length:q},(_,i)=>i<s?i:q+i-s);
  for(const K of match(U)){
   const H=new Set();
   for(const [i,j] of [...M,...K])if(i<s&&j<s){
     const key=i*s+j;if(H.has(key))H.delete(key);else H.add(key);
   }
   const E_H=[...H].map(k=>[Math.floor(k/s),k%s]);let W=0,E=0;
   for(let x=0;x<1<<s;x++)W+=f(E_H,x);
   for(let x=0;x<1<<(2*q-s);x++)E+=f(M,x)*f(K,x);
   if(E!==W*2**(q-s))throw Error([m,s,W,E]);n++;
  }
 }
}
if(n!==1068)throw Error(n);
for(let r=4n;r<=100n;r++)for(let s=1n;s<r;s++)
 if((2n*r-s)*((1n<<s)-1n)>=s*((1n<<r)-1n))throw Error([r,s].map(String));
```

## Actual-prime audit: matching optimality is not a deterministic theorem

A contemporaneous [disjoint-bank fluctuation proof](https://github.com/eliottcassidy2000/math/blob/51bd04636d652c4e313b1621e6d91e960feeb2a0/research/gilbreath-fair-pascal-disjoint-edit-gaussian-gumbel.md) obtains the fair Gaussian–Gumbel law within matching banks. The distinction here is the competition against **all** low-degree banks and the exact correlation for a specific pair. The following audit checks whether the fair asymptotic optimization has a deterministic counterpart on the prime tape.

Start with half-gaps from 3 and use the initial N=2^k true half-gaps at each listed endpoint, reversed at the endpoint. Transform their parities and compute the full Walsh vector. If A_u is the signed sum over output addresses containing every bit of u, then the updated signed sum for two distinct raw flips is exactly S−2A_u−2A_v+4A_(u∨v). An exhaustive search over all pairs of addresses of weights 0, 1 or 2, plus zero or one flip, gives:

| k | Last prime | Unedited S | Max absolute, all low-degree banks | Max absolute, matching banks |
|--:|--:|--:|--:|--:|
| 12 | 38,903 | -98 | 274 | 274 |
| 13 | 84,053 | 54 | 306 | 286 |
| 14 | 180,533 | 270 | 458 | 458 |
| 15 | 386,119 | -310 | 610 | 602 |
| 16 | 821,651 | 130 | 1078 | 1078 |
| 17 | 1,742,563 | -66 | 1242 | 1242 |
| 18 | 3,681,151 | -694 | 1902 | 1754 |
| 19 | 7,754,113 | 78 | 2902 | 2902 |
| 20 | 16,290,089 | 1838 | 3818 | 3290 |

At 16,290,089 the maximizing raw addresses 68 and 16,388 share the bit 4: the edited signed sum is 3,818, versus a maximum of 3,290 in absolute value over disjoint two-bit banks. Across these nine nested prefixes the matching maximum is strictly smaller in four cases. A finite sample neither rejects the fair *asymptotic* claim as an approximation to prime data nor demonstrates it. It does show that an actual-prime proof cannot discard all overlaps by a deterministic comparison. This complements the [local-normality countermodel](https://github.com/eliottcassidy2000/math/blob/c758b90edfa7eb9bdac5eac8ba30fae33c438742/research/littlewood-gilbreath-polylog-local-normality-late-failure.md), where local raw signs and deep Pascal signs can differ sharply.

```js

const X=16500000,L=1<<20, z=new Uint8Array((X>>4)+1), raw=new Uint8Array(L), ends=new Map();
function mark(x){return z[x>>4]&(1<<((x>>1)&7));}
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
let n=0,last=3;for(let p=5;p<=X&&n<L;p+=2)if(!mark(p)){raw[n++]=((p-last)>>1)&1;last=p;if((n&(n-1))===0)ends.set(n,p);}
if(n!==L)throw Error(n);
function summarize(k){
 const N=1<<k,v=new Int32Array(N);
 for(let i=0;i<N;i++)v[i]=raw[N-1-i];
 for(let b=1;b<N;b<<=1)for(let i=0;i<N;i++)if(i&b)v[i]^=v[i^b];
 for(let i=0;i<N;i++)v[i]=1-2*v[i];
 const signs=v.slice();
 for(let b=1;b<N;b<<=1)for(let i=0;i<N;i+=2*b)for(let j=i;j<i+b;j++){
  const x=v[j],y=v[j+b];v[j]=x+y;v[j+b]=x-y;
 }
 const A=new Map(),S=v[0],p=(x)=>{let c=0;while(x){x&=x-1;c++;}return c;};
 function read(a){
  if(A.has(a))return A.get(a);
  let w=0;for(let j=a;;j=(j-1)&a){w+=p(j)%2?-v[j]:v[j];if(!j)break;}
  const x=w/2**p(a);if(!Number.isInteger(x))throw Error("integer");A.set(a,x);return x;
 }
 const bank=[0,...Array.from({length:k},(_,i)=>1<<i)],quadratics=[];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){const a=(1<<i)|(1<<j);bank.push(a);quadratics.push(a);}
 let max=[Math.abs(S),[null,null]],mm=[0,[null,null]],apos=[-Infinity,[]],amin=[Infinity,[]],cmax=-Infinity;
 function check(x,a,b){
  if(Math.abs(x)>max[0])max=[Math.abs(x),[a,b]];
  if(x>apos[0])apos=[x,[a,b]];
  if(x<amin[0])amin=[x,[a,b]];
 }
 for(let i=0;i<bank.length;i++){
  const a=bank[i];check(S-2*read(a),a,null);
  for(let j=i+1;j<bank.length;j++){
   const b=bank[j],x=S-2*read(a)-2*read(b)+4*read(a|b);
   check(x,a,b);
   if(p(a)===2&&p(b)===2&&!(a&b)){
    if(Math.abs(x)>mm[0])mm=[Math.abs(x),[a,b]];
    cmax=Math.max(cmax,Math.abs(x-S/4));
   }
  }
 }
 for(const [val,[a,b]] of [apos,amin]){
  let direct=0;
  for(let x=0;x<N;x++)direct+=signs[x]*((Number(a!==null && (x&a)===a)^Number(b!==null && (x&b)===b))?-1:1);
  if(direct!==val)throw Error("direct Walsh mismatch");
 }
 return {k,end:ends.get(N),S,max,mm,apos,amin,cmax};
}
const got=[12,13,14,15,16,17,18,19,20].map(summarize);
const want=[[38903,-98,274,274,249.5],[84053,54,306,286,299.5],[180533,270,458,458,390.5],[386119,-310,610,602,551.5],[821651,130,1078,1078,1045.5],[1742563,-66,1242,1242,1258.5],[3681151,-694,1902,1754,1687.5],[7754113,78,2902,2902,2882.5],[16290089,1838,3818,3290,3173.5]];
if(JSON.stringify(got.map(r=>[r.end,r.S,r.max[0],r.mm[0],r.cmax]))!==JSON.stringify(want))throw Error(JSON.stringify(got));

```
