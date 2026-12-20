# Closed Smith factors for ordinary shortening with separated valuations

This extends [Hardy's heterogeneous Ferrers calculation](https://github.com/eliottcassidy2000/math/blob/0783b2d26f2ad3d204bfa1eb9445927aa9000975/research/hardy-bsd-ordinary-jet-ferrers-smith-all-primes.md) in the ordinary one-register setting. It does not identify the mixed-family maps.

Let S be the one-place shift in T jets, and M=∏_(i=1)^K (q^(a_i)I+S) with a_1≥⋯≥a_K≥0 and K≥T−1. For j=1,…,T put m=T−j. For j-minors the smallest possible valuation is bounded below by
```
L_j = j (a_(m+1)+⋯+a_K).
```
If m=0, m=K, or a_m>a_(m+1), equality holds. In particular if all the boundaries m=1,…,T−1 that are interior to the list separate distinct valuations, the exact Smith exponents are consecutive differences L_j−L_(j−1). This works even at the smallest prime; the three factors with valuations 3,2,1 on three jets give (1,5,12).

**Proof by paths, without enumerating diagrams.** Expand the jth exterior power of the bidiagonal product by Cauchy–Binet. In one factor, a nonzero minor corresponds to a unique order-preserving assignment, each of its j indices staying or advancing by one. Its coefficient is positive and its exponent is a_i times the number that stay. All paths have at most jm advances, since the largest possible difference in index sums from any source set to any destination set is j(T−j). Each factor can contribute at most j advances. To save the largest valuation, spend all those advances on the m largest a_i. This proves the lower bound. On the bottom-left minor there is a path that does exactly that, staying elsewhere. If the boundary separates distinct valuations, this is the only minimal path: the total displacement is already exactly jm, and any exchange from the selected factors loses valuation savings. The two extreme m values are unique in the same way. The resulting initial coefficient is one, so there is no cancellation.

**Single tie at the boundary (any multiplicity).** Suppose h of the a_i strictly exceed a_m, and c factors equal a_m, so u=m−h is the number of full-step equivalents spent in the tie group. In the bottom-left minor every leading path advances all indices in the h high factors and stays in the low factors. Reorder the commuting factors and count the remaining paths. The coefficient after removing q^L_j, modulo q, is
```
det[ binom(c,u+i−l) ]_(0≤i,l<j).
```
This integer counts the noncrossing paths within the tie group, and is computable by the factorial product in the [carry-free staircase note](https://github.com/eliottcassidy2000/math/blob/a3efd343ff4a1896c246fb8ed1be62a57249fd83/research/hadamard-bsd-ordinary-shortening-carry-free-smith-spectrum.md). Whenever it is a unit the same sharp formula holds. If not, this coefficient detects the need to inspect the deeper Ferrers layers, not automatically the exact correction. With all a_i equal, the tie is the whole sequence, recovering the single-power corner coefficient.

The companion replay exhausts minors in 288 separated examples at q=2,3,5.
```js

function subsets(n,k,a=0){if(!k)return [[]];const r=[];for(let i=a;i<=n-k;i++)for(const x of subsets(n,k-1,i+1))r.push([i,...x]);return r;}
function det(m){if(!m.length)return 1n;let s=0n;for(const [j,v] of m[0].entries())s+=(j%2?-v:v)*det(m.slice(1).map(row=>row.filter((_,i)=>i!==j)));return s;}
function vq(x,p){if(!x)return Infinity;let d=0;while(x%p===0n){d++;x/=p;}return d;}
function demo(a,T,q){const p=BigInt(q),k=a.length;let c=Array(T).fill(0n);c[0]=1n;for(const u of a)c=c.map((z,i)=>p**BigInt(u)*z+(c[i-1]??0n));let last=0,out=[];
 for(let j=1;j<=T;j++){let z=Infinity;const S=subsets(T,j);for(const I of S)for(const J of S)z=Math.min(z,vq(det(I.map(i=>J.map(l=>c[i-l]??0n))),p));const target=j*a.slice(T-j).reduce((x,y)=>x+y,0);if(z!==target)throw Error([a,T,q,j,z,target]);out.push(z-last);last=z;}return out;}
let count=0;for(const q of [2,3,5])for(let k=1;k<=6;k++)for(let T=1;T<=Math.min(5,k+1);T++)for(let s=0;s<=3;s++){demo(Array.from({length:k},(_,i)=>(s+1)*(k-i)),T,q);count++;}
console.log(count,demo([3,2,1],3,2));
```
