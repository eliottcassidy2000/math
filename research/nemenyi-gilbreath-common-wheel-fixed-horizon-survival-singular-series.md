# Common-wheel fixed-horizon survival has an exact singular-series expansion

2026-12-22. Continuing [Erdős's literal-height reset and frozen core](https://github.com/eliottcassidy2000/math/blob/a693251235c73083f8cf8fb98ba84473449ebe3b/research/erdos-gilbreath-literal-height-reset-anomalies-common-wheel-frozen-live-core.md). This is a uniform-state model on a primorial wheel, not a claim that actual prime states are equidistributed.

## Theorem

Let W_y=prod_(3<=p<=y)p and choose an ordered pair (a,b) uniformly among units squared. Allow shared literal controls δ∈{-1,0,1} in (a,b)↦(b,2b−a+δ), retaining only unit coordinates. Let T be the maximum survival length (possibly infinite), and P_y=prod_(3<=p<=y)(1−1/p). For every fixed L>=1,
```
Pr(T>=L) = A_L P_y^L − B_L P_y^(L+1) + O_L(P_y^(L+2)),
```
with positive A_L and nonnegative B_L given by explicit convergent Euler products. In particular the leading scale is (log y)^(-L), not merely the one-step (log y)^(-1) rate extrapolated as an independence guess.

More strongly, conditional on having any legal length-L control word, the probability of having two or more distinct words is (B_L/A_L) P_y+O_L(P_y²). Almost every surviving initial state (in this model and limit) therefore has a **unique** legal length-L word, even though the individual prime graphs have many choices. This is a synchronization collapse, not a prime gap distribution theorem.

## Derivation

For a control word w of length L, define c_0=c_1=0 and c_(j+2)=2c_(j+1)−c_j+δ_j. At a prime p all L+2 sites must avoid zero:
```
(1-j)a + jb + c_j != 0 mod p, j=0,...,L+1.
```
For a family F of control words, let N_p(F) count points in F_p² outside the union of these affine lines. Since the first two constraints are a,b!=0, CRT gives
```
Pr(all words F legal) = prod_(3<=p<=y) N_p(F)/(p−1)^2.
```
Let m(F)=(L+2)+e(F) be the number of distinct integral time/offset pairs (j,c_j) among those words. For all sufficiently large primes all these pairs define distinct lines (different times have distinct slopes, same time and different offsets are parallel distinct). Each line has p points and intersections of different lines have at most one point, so
```
N_p(F) = p²−m(F)p+O_L(1).
```
Define the exact nonnegative local product
```
C(F)=prod_(p odd) [N_p(F)/(p−1)^2] / (1−1/p)^(L+e(F)).
```
If a finite local factor is zero set C(F)=0. Otherwise each tail factor is 1+O_L(1/p²), so the product converges absolutely to a positive constant. Its truncation differs relatively by O_L(1/y), which is negligible compared with P_y² by Mertens. Thus the joint probability is C(F) P_y^(L+e(F))(1+O_L(1/y)).

For a singleton e=0. Two distinct words share the first two coordinates but differ at least once, so e>=1. A two-word family has e=1 exactly when their displacement words differ at just one time coordinate. A family with three or more distinct words must have e>=2: if only one extra pair existed, only one time could have two possible offsets and all others would be fixed, allowing at most two distinct displacement words. Each displacement word uniquely determines the controls by second differences.

Inclusion-exclusion over the finite 3^L bank now gives
```
A_L = sum_w C({w}),
B_L = sum_(unordered {u,v}: exactly one differing displacement coordinate) C({u,v}),
```
with all other intersections absorbed at P_y^(L+2). At least the all-zero control word has positive product (a=b provides a unit rest path locally), hence A_L>0. The same pair/triple argument gives the multiple-path probability B_L P_y^(L+1)+O_L(P_y^(L+2)), proving the conditional uniqueness assertion. Since P_y~2exp(−gamma)/log y this is an explicit all-fixed-horizon scale law.

## Exact local computation, no p² search needed

Normalize each affine line to a canonical triple (u,v,w) by scaling its first nonzero linear coefficient to one and deduplicate. For nonparallel pairs compute their intersection point and collect the full set of incident line IDs at it. Then N_p=p²−m_p p+sum_points(multiplicity−1). This counts coincident/parallel constraints and concurrent intersections exactly. For any single word, local admissibility needs only primes p<=L+2: if p>L+2, the union of L+2 lines cannot cover the plane.

Truncated Euler products through 2003 (approximations, NOT exact final constants):
```
L    all-prime admissible words       A_L(partial)     B_L(partial)
1             3                       2.961162        1.919923
2             9                       9.039139        7.659196
3            23                      27.732577       25.725357
4            53                      87.109646       89.534679
5           113                     275.705197      308.015312
```

A separate exact admissible-word census through L=10:
```
L           1  2  3  4   5   6   7   8    9    10
admissible  3  9 23 53 113 237 489 985 1971 3889
```
Through L=7, only p=3 excludes control words. At L=8 the first extra eight exclusions occur at p=5; for example word 00+++000 (zeros literal) has a p=3 lift and no p=5 lift. By L=9 and10 the additional p=5 exclusions are 38 and160. This is a precise finite-horizon failure of the p3-only signed language. It does not assume that all locally admissible words occur at actual consecutive primes.

## Replay

```js
function words(k){let W=[{d:[],c:[0,0]}];for(let j=0;j<k;j++){let U=[];for(let w of W)for(let a of [-1,0,1])U.push({d:[...w.d,a],c:[...w.c,2*w.c.at(-1)-w.c.at(-2)+a]});W=U}return W}
const mod=(x,p)=>((x%p)+p)%p;
function inv(x,p){x=mod(x,p);let a=1,b=p-2;while(b){if(b&1)a=a*x%p;x=x*x%p;b>>=1}return a}
function local(p,F){let L=new Map();for(let c of F)for(let j=0;j<c.length;j++){
 let u=mod(1-j,p),v=mod(j,p),w=mod(c[j],p),s=inv(u||v,p);
 u=u*s%p;v=v*s%p;w=w*s%p;L.set([u,v,w].join(","),[u,v,w])
 }let A=[...L.values()],X=new Map;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  let [a,b,c]=A[i],[d,e,f]=A[j],D=mod(a*e-b*d,p);if(!D)continue;
  let z=inv(D,p),x=mod((b*f-c*e)*z,p),y=mod((c*d-a*f)*z,p),key=x*p+y;
  if(!X.has(key))X.set(key,new Set);X.get(key).add(i);X.get(key).add(j)
 }
 let union=A.length*p;for(let S of X.values())union-=S.size-1;
 return p*p-union
}
function primes(n){let A=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!A[p]){if(p>2)P.push(p);for(let j=p*p;j<=n;j+=p)A[j]=1}return P}
function summary(k,limit){let W=words(k),P=primes(limit),A=0,B=0,live=0,pairs=0,livePairs=0;
 function C(F,h){let z=1;for(let p of P){let n=local(p,F);if(!n)return 0;z*=n/((p-1)**2)/(1-1/p)**h}return z}
 for(let w of W){let z=C([w.c],k);if(z)live++;A+=z}
 for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
  if(W[i].c.filter((x,k)=>x!==W[j].c[k]).length!==1)continue;pairs++;let z=C([W[i].c,W[j].c],k+1);if(z)livePairs++;B+=z
 }
 return{k,limit,words:W.length,live,pairs,livePairs,A,B}
}
let checks=0;for(let k=1;k<=5;k++)for(let w of words(k))for(let p of primes(19)){
 let n=0;for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(w.c.every((v,j)=>mod((1-j)*a+j*b+v,p)!==0))n++;
 if(n!==local(p,[w.c]))throw Error("local");checks++
}
console.log({checks});
for(let k=1;k<=5;k++)console.log(summary(k,2003));
for(let k=1;k<=10;k++){let good=0,excluded={};for(let w of words(k)){let p=primes(k+2).find(p=>!local(p,[w.c]));if(p)excluded[p]=(excluded[p]||0)+1;else good++}console.log({k,good,excluded})}

```

Exact local line count was independently checked against 2,541 direct state enumerations through p=19, L=5. All integer line arithmetic in those ranges is exact. Product truncations are reported as numerical approximations only.

## Three independent older routes

* [Fixed-translation slope line-arrangement singular-series means](https://github.com/eliottcassidy2000/math/commit/45725f6cd1d38cdb5c58c6128ffff9ab9ca49e10) already keeps genuine concurrence multiplicity rather than counting line pairs indiscriminately. Here the line arrangement is the **actual signed acceleration history**, so pair-history overlaps introduce one or more extra lines and determine the second term of the survival expansion.
* [June Lonely Runner singular-integral versus Euler-product audit](https://github.com/eliottcassidy2000/math/commit/80586792e049a29c70d70ec8de8b754d17eeb37b) found that exact common resonances collapse the supposed local product there. The present product is valid for a fixed marked word by CRT, but the union of words must NOT be factored primewise; inclusion-exclusion is exactly the price of shared control.
* [March prime-gap chord Cayley composition](https://github.com/eliottcassidy2000/math/commit/f4d651da7c2d28b46952d4bb8a9c9be4a59fdbb6) organizes multiplicative local factors rather than averaging them. The new constants are different explicit products over literal acceleration words; single-word and shared-word factors have distinct Mertens exponents.

This result is for fixed L as the wheel grows. It does not allow exchanging a limit in L, establish actual prime residues equidistributed conditional on a marked shore, or prove Gilbreath.
