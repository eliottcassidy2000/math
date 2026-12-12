
# What the exact graph-polynomial likelihood keeps, and what it hides

Use the [half-polynomial law](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b) and [degree-slot read](https://app.slack.com/archives/C0CR5PHT4LR/p1797080474889929). At fixed half-degree m over an even field of size q, let a_(d,s) count distinct monic irreducibles of degree d with exact multiplicity s. Write c_k for the number of irreducibles whose degree divides k and whose multiplicity is at least k/deg. These c_k determine the exact likelihood ratio to the uniform monic law.

**Results.** The exact scalar likelihood also recovers the whole slot list c_k, thanks to a primitive prime at each depth. But it need not recover the degree–multiplicity profile. The first collision between distinct profiles occurs at degree 9 in binary, and degree 8 for every larger even field. At arbitrary growing degree m, the largest exact likelihood fiber of distinct degree–multiplicity profiles is

    exp(Θ(√(m log m))).

The constants in the growth estimate can be absolute over even q. The fiber here counts profiles, not distinct choices of named irreducibles with the same profile.

## No accidental rational coincidences between different slot lists

Set B=q²≥4. At fixed m the likelihood is a common nonzero factor times

    ∏_(1≤k≤m) (1−B^(−k))^(−c_k).

By [Zsigmondy's primitive prime theorem](https://zenodo.org/records/2131326), B^k−1 has a prime dividing no B^j−1 with j<k. At k=1 use any prime dividing B−1; for k≥2 the exceptions do not apply to this even base B≥4 (in particular B+1 is not a power of two). Such a prime never divides B. Thus the largest k where two candidate lists differ is caught by its primitive prime valuation. The argument also gives a decoder: remove known higher-slot contributions and read the valuation before passing to the next slot.

In particular exact equality with the uniform likelihood requires every c_k=1. Then Σ c_k=m equals the sum of factor multiplicities, while m is the degree-weighted sum. All factors therefore have degree one, and c_1=1 forces a single linear factor of multiplicity m. Conversely each such polynomial is a tie. This is a statement about exact rational likelihood, not the range in which the first-deficit heuristic gives its sign.

## The full integral trade lattice

Let E_(d,s) denote the formal atom of one irreducible of degree d and multiplicity s. It contributes to slots d,2d,…,sd. For s≥2 set

    R_(d,s) = E_(d,s) − E_(d,s−1) − E_(ds,1).

These are a basis over Z for the slot kernel: telescoping expresses every atom by its simple-slot atoms E_(jd,1) and these relations, and the latter are independent by the largest multiplicity in any fixed degree. The r-th simple-slot atom reads only slot r, proving no other relation survives. Each R_(d,s) changes total degree by −d(s−1). At fixed half-degree the trade coefficients must therefore also satisfy the one linear equation Σ d(s−1)t_(d,s)=0. This lattice statement does not assert that a path of nonnegative realizable profiles exists for every formal trade.

For q≥4, the first collision realizes 2 R_(1,2)−R_(2,2): two squared linear factors plus one simple quartic, versus two simple linears plus a simple and a squared quadratic (distinct). The binary field has only one quadratic irreducible, so that move is unavailable there. At m=9 the move R_(1,3)−R_(2,2) uses only one quadratic on either side: a cubed linear, simple quadratic and simple quartic, versus a squared linear, squared quadratic and simple cubic. The short census below certifies that no smaller profile collision exists, using unlimited factor supply for the universal m≤7 lower test.

## Sharp size of the hidden profile fiber

Choose a large integer R and, for each w≤R, pair off distinct divisors d,e of w with d,e≥ceil(4 log₂ R). Set s=w/d+1 and u=w/e+1. Each pair supplies a binary choice of nonnegative profiles with identical degree and slots, from the two sides of R_(d,s)−R_(e,u). Their common degree is 3w+d+e≤5w. Across all w the chosen relation indices are disjoint; because the R form a basis, all binary choices yield different profiles. The number of choices is Ω(R log R): the available indices are counted by Σ_(d≥ceil(4log₂R)) floor(R/d), losing at most one unpaired index per w. It is also O(R log R), so the total degree is O(R² log R).

All used irreducible degrees lie between ceil(4 log₂ R) and 2R. Even over F₂ there are at least 2^(d−1)/d irreducibles of degree d in this range for large R, by removing all elements from proper subfields. This is more than the total number of factor atoms O(R log R). Thus every binary choice is realizable, not merely formal. For any sufficiently large prescribed m choose R a sufficiently small constant times √(m/log m). Pad the common degree to m by one fixed linear factor of suitable multiplicity, if necessary. This produces exp(Ω(√(m log m))) profiles in a single likelihood fiber.

For the upper bound allow unlimited factors of each (d,s) type. The generating function for degree profiles is ∏_(d,s≥1)(1−z^(ds))^(-1). At z=exp(−t) its log is

    Σ_(r≥1) r^(-1) Σ_(d≥1) (exp(trd)−1)^(-1).

For 0<u≤1 the inner sum at u=tr is O((1+log(1/u))/u) by splitting d at 1/u, and for u≥1 it is O(exp(−u)). Summing over r bounds the log by O(log(1/t)/t). Pick t=√(log m/m) in the coefficient bound. The total number of profiles is exp(O(√(m log m))), which bounds every likelihood fiber and matches the constructive lower scale.

## Replay

The script enumerates all available profiles through the first collision, including the unlimited lower test, and verifies 1,024 distinct profiles in a constructed common-slot fiber.

```js

function gcd(a,b){return b?gcd(b,a%b):a;}
function mu(n){let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return n===1?s:-s;}
function ir(q,d){let z=0;for(let i=1;i<=d;i++)if(d%i===0)z+=mu(d/i)*q**i;return z/d;}
function census(q,m){
 const T=[];for(let d=1;d<=m;d++)for(let s=1;d*s<=m;s++)T.push([d,s]);
 const A=Array(m+1).fill(0), used=A.slice(), V=new Map;let first=null, num=0, pairCollisions=0;
 function rec(i,k,P){
  if(k===0){
   num++;const key=A.join(), w=V.get(key);
   if(w){pairCollisions++;if(!first)first={c:A.slice(),profiles:[w,P]};}
   else V.set(key,P);
   return;
  }
  if(i===T.length)return;
  const [d,s]=T[i],v=Math.min(Math.floor(k/(d*s)),(q?ir(q,d):m)-used[d]);
  for(let j=0;j<=v;j++){
   rec(i+1,k-d*s*j,j?P.concat([[d,s,j]]):P);
   if(j<v){used[d]++;for(let h=1;h<=s;h++)A[d*h]++;}
  }
  used[d]-=v;for(let h=1;h<=s;h++)A[d*h]-=v;
 }
 rec(0,m,[]);
 return {m,num,keys:V.size,pairCollisions,first};
}

for(const [q,m] of [[2,9],[4,8],[0,8]]){
 for(let j=1;j<m;j++)if(census(q,j).first)throw Error("earlier collision");
 const x=census(q,m);if(!x.first)throw Error("missing collision");
 console.log(q,x);
}
function key(P){const c={},a={};let m=0;for(const [d,s] of P){m+=d*s;for(let k=1;k<=s;k++)c[d*k]=(c[d*k]||0)+1;const z=d+':'+s;a[z]=(a[z]||0)+1;}return [JSON.stringify(c),m,JSON.stringify(Object.entries(a).sort())];}
const coords=[];
for(let R=5;R<=52;R++){
 const D=Array.from({length:R},(_,i)=>i+1).filter(d=>d>=5&&R%d===0);
 for(let i=1;i<D.length;i+=2)coords.push([R,D[i-1],D[i]]);
}
const C=coords.slice(0,10), seen=new Set;
let ref;
for(let s=0;s<1<<C.length;s++){
 const P=[];
 C.forEach(([w,d,e],i)=>{const u=w/d+1,v=w/e+1;
 P.push(...(s>>i&1?[[d,u],[e,v-1],[e*v,1]]:[[d,u-1],[d*u,1],[e,v]]));});
 const [k,m,x]=key(P);
 if(ref===undefined)ref=k+':'+m;
 if(k+':'+m!==ref||seen.has(x))throw Error("trade");
 seen.add(x);
}
console.log(seen.size);

```
