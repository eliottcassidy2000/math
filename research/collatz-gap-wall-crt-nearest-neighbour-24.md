# Meet-in-the-middle CRT nearest-neighbour solver for the rank-gap wall

Extend the [twenty-step deterministic wall](https://github.com/eliottcassidy2000/math/commit/a19db7e4bfc261979038aead3cf88860fd4ce185) and [short dyadic receipt bank](https://app.slack.com/archives/C0CR5PHT4LR/p1798241821352729). Fixed rank rotation and binary lifts as before.

For a prescribed word of wrap bits, each transfer is d_i u_(i+1)=a_i u_i+e_i, where (d,a,e)=(8,9,{−2,0,2}) or (4,3,{−1,0,1}). Integrality determines e from u as in the previous note. Instead of testing positive seeds one at a time, split the word at its midpoint. Any prefix intercept word gives P x=A u+C with P a power of two, A a power of three, x the midpoint. Integrality of x implies integrality at every intermediate prefix site by the same parity persistence proof as for the rank compiler; equivalently in backward order odd denominator persistence works. For the suffix, B y=U x+G with B a power of two and U a power of three. So x must satisfy
  x ≡ β=C P^(-1) (mod A),    x ≡ γ=−G U^(-1) (mod B).
These two equations are sufficient as well. If x>0, every integer intermediate in both directions is >0: inverse numerators d_i u_(i+1)−e_i and forward numerators a_i u_i+e_i are strictly positive. No positivity relaxation is used in the solver.

For each fixed prefix C, write x=β+A t, 0≤β<A. Construct and sort the suffix bank T={γ A^(-1) mod B}. Then the minimum positive x among all suffix choices is the cyclic successor in T of β A^(-1) mod B (strict successor if β=0 and the difference would be zero), and t is its forward circular difference. Recover u=(P x−C)/A. For fixed C this is monotone in x, so taking the minimum over prefix words gives the **exact absolute minimum seed**, not only a residue lower bound. Complexity O(poly(L)·3^ceil(L/2)) in arithmetic operations, independent of the seed height. The recurrence C←a_i C+e_i P_i generates the intercept words. A one-word split into two named half charts is the structural analogue of the [feedback-one absolute half-chart division](https://app.slack.com/archives/C0CR5PHT4LR/p1798241871846749).

## Exact results
For the slope interval [29/100,291/1000], no rational breakpoint of denominator ≤24 lies inside, so the mechanical factor banks are still exactly the 21 and 25 factors at 29/100. The solver independently gives:
- L=20: min 2,872,718 with the three previously listed words.
- L=24: min **32,166,986** with exactly one word 010001001000100100100010, midpoint 39,171,197, endpoint 31,800,364. Direct integer replay confirms every transfer.

Consequently in the physical binary-lift rank model at M≥10000, all but at most 48 rank gaps have size at least 32,166,986. For k>49, M>64,333,972(k−49). For prefix simulation there is a stronger *named* test: let E={k−1−tr, k−r−1−tr mod k: 0≤t<24}. For any two observed ranks i<j, reject if
  v_j−v_i < 32,166,986·(j−i−|E∩[i,j)|).
This is the exact safe-gap count, not a blanket 48-gap discount applied independently at every seam. E can be computed directly from (k,r) and sorted before any candidate simulation. It plugs into the short receipt bank without a k-site array. It does not yet imply a new unrestricted Collatz cycle cutoff.

## Reproducible solver
The small half-bank intercept coefficients fit in exact binary64 integers for these two lengths (each half ≤12). CRT inversion, products, and final comparisons use BigInt. For longer lengths use BigInt in bank as well.
```js
function inv(a,b){let r=a,s=b,x=1n,y=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}if(r!==1n)throw Error("gcd");return (x%b+b)%b}
const mod=(a,b)=>(a%b+b)%b;
function bank(w){let a=1,p=1,c=new Float64Array([0]);for(let z of w){const d=z?4:8,m=z?3:9,e=z?1:2,cc=new Float64Array(c.length*3);for(let i=0;i<c.length;i++){let v=m*c[i];cc[3*i]=v-e*p;cc[3*i+1]=v;cc[3*i+2]=v+e*p}c=cc;a*=m;p*=d}return {a:BigInt(a),p:BigInt(p),c}}
function words(L){let ps=[...new Set([0,...Array.from({length:L},(_,j)=>(100-29*(j+1)%100)%100)])].sort((x,y)=>x-y);return ps.map(p=>Array.from({length:L},(_,j)=>Math.floor((29*(j+1)+p)/100)-Math.floor((29*j+p)/100)))}
function calc(L){let best=null,hits=[],cache=new Map();for(let w of words(L)){let l=L>>1,pr=bank(w.slice(0,l)),su=bank(w.slice(l)),A=pr.a,P=pr.p,B=su.p,ip=inv(P%A,A),ia=inv(A%B,B),factor=inv((su.a*A)%B,B);
let T=new Float64Array(su.c.length);for(let i=0;i<T.length;i++)T[i]=Number(mod(-BigInt(su.c[i])*factor,B));T.sort();
let cur=null,localX=null;
for(let i=0;i<pr.c.length;i++){const C=BigInt(pr.c[i]),beta=mod(C*ip,A),target=Number(mod(beta*ia,B));let lo=0,hi=T.length;while(lo<hi){let mid=(lo+hi)>>1;if(T[mid]<target||(beta===0n&&T[mid]===target))lo=mid+1;else hi=mid}const t=lo<T.length?BigInt(T[lo]-target):BigInt(T[0]-target)+B;const x=beta+A*t,u=(P*x-C)/A;if(u<=0n||((P*x-C)%A))throw Error("positivity/residue");if(cur===null||u<cur){cur=u;localX=x}}
if(best===null||cur<best){best=cur;hits=[]}if(cur===best)hits.push({w:w.join(""),u:String(cur),middle:String(localX)});}
return {L,min:String(best),hits}}

console.log(calc(20));console.log(calc(24));
```
The next analytic question is a lower bound on these two-bank separations as L→∞; the experimental exponential-looking growth is not a proof. The DRT marked lattice and descent torsor discussions distinguish genuine named CRT gluing from the product of two separate moduli here.
