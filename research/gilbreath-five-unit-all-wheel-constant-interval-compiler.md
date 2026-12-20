# The eleven five-unit collars are the full optimum; four intervals suffice per wheel

Fix a prime q>=11 with q=1 mod 3. Cap raw half-gaps at q+5 and require a positive q-multiple run in the second normalized absolute-difference row. [Euler's eleven templates](https://github.com/eliottcassidy2000/math/blob/1f9bc3e39983cf85dc84a043410a274371cc0f71/research/euler-gilbreath-five-unit-all-wheel-eleven-collars.md) compute the exact recurrent shore-graph ceiling. Two further steps give the exact **full** admissibility ceiling and a faster computation: outside endpoints cannot improve it, and each wheel can be tested without expanding the repeated word.

## 1. Outside endpoints cannot improve a recurrent word

From [Lagrange's endpoint analysis](https://github.com/eliottcassidy2000/math/blob/59da146be6e243a7093f4f668c903e7c078622e2/research/lagrange-gilbreath-five-unit-exact-multi-blocker-and-log-scale.md), short and long distances alternate, so every interior gap touches a long step and belongs to [1,5] or [q+1,q+5]. Only the two raw endpoints could be outside. By [Littlewood's audited graph](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md), an acyclic shore path has at most 6 gap vertices, hence at most 8 gaps after the two allowances. A recurrent shore path can be reversed into the incoming orientation (3,4,q+5,q+4).

A raw endpoint outside the shores must attach by a short step, which has size 1 in this orientation. The only shore values that could touch it are 5 and q+1 (toward 6 and q). At the outgoing end of the cycle neither occurs: any exit would be after a cyclic gap, because the cycle has no outgoing shore collar. At the incoming end, 5 occurs only as the start of collar (5), and q+1 occurs only as the start of the full five-gap collar. In both, the *next* step is short (5 to 4, or q+1 to q+2), so any extra preceding step would have to be long. This rules out all outside endpoints attached to a recurrent word. Reversal covers the second orientation.

Finally a recurrent template always realizes 9 admissible raw gaps. Only wheels 2,3,5,7 can cover the ten marked endpoints. With orbit phases zero-based as above, the empty collar at phase 0 works for q mod 35 in {2,3,8,12,13,17,18,22,23,27,32,33}; the empty collar at phase 3 works for {1,6,11,16,26,31}; the full five-gap collar works for {4,9,19,24,29,34}. The rows follow by comparing the ten prefix sums modulo 3,5,7, with q=1 mod 3. This exhausts the 24 units mod 35. Thus the acyclic case cannot match the optimum, and the eleven recurrent templates compute the full optimum.

## 2. Constant-size interval union instead of materializing the tape

Fix one template, m raw gaps, collar length c, and m-c=4B+r with 0<=r<4. Following the fixed collar, there are four families of marked half-offsets of the form a_i+jS (0<=j<B), where S=2(q+8), plus at most three trailing marks. Include the collar endpoints independently. For each odd wheel prime p not dividing S, multiply all marks by S^-1 mod p. The four families become four circular integer intervals of length B. The collar and trailing marks remain singletons. Split wrapped intervals at zero, sort, and merge; missing residues equal p minus the union length. If p divides S, each family collapses to a singleton. Parity has one surviving starting class. This is the exact number of allowed translations at each wheel separately; the marked word is held fixed across all wheels. CRT gives the product of these counts for the corresponding finite wheel. It does not assert that the marked offsets are realized by consecutive primes.

Existence of an admissible word of at least m gaps is monotone, by taking prefixes in the full model. With p0 the first odd prime not dividing S, no template admits 4p0 completed cycle gaps: the same named intra-period mark then covers p0 residues. With a maximum collar of 5, binary search in [9,4p0+5] suffices. Only primes at most m+1 can cover all endpoint residues. With inverses precomputed and a prime sieve, the compiler uses O(pi(4p0+6) log p0) chart operations after the inverses; the number of intervals per chart operation is bounded uniformly. This removes the linear tape-length factor from each wheel test.

## 3. Early actual-prime exceptions

If m is the exact raw admissible ceiling, an actual block of m+1 gaps must start at a prime at most m+2: some wheel prime p<=m+2 covers all its endpoints, and the only prime divisible by p is p itself. Check those short initial prime prefixes beginning at 3. For all **1,609** eligible q<=30,000, the **7,858** early starts are excluded. Thus each computed ceiling m gives the unconditional upper bound m-2 on actual second-row runs for that q under its cap, though attainment is not claimed. The successive record values in this range are (q,m)=(13,15),(67,16),(307,18),(937,28); in particular no eligible q in that range exceeds 26 actual outputs. The compiler also matches all six original Lagrange full ceilings. Its wheel union matched 283,976 direct marked-set counts over q<=500 and lengths less than 44.

Archive transfers: [square-sum reflection and the marked entry](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) identify which side a collar can touch; the [Collatz phase-slip interval ledger](https://github.com/eliottcassidy2000/math/blob/604c11b73d28112807ad6ab3aef3de6d306fcb3d/research/collatz-rotating-cut-farey-phase-slip-occupancy.md) suggests reading intervals in the rotating coordinate rather than the physical tape; the [two-chart gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md) explains why the same named template must survive every wheel.

```js
const mod=(x,p)=>(x%p+p)%p;
function primes(n){const P=[];for(let k=2;k<=n;k++)if(P.every(p=>p*p>k||k%p))P.push(k);return P;}
function first(q){for(let n=3;;n+=2){if((q+8)%n===0)continue;let p=true;for(let a=3;a*a<=n;a+=2)if(n%a===0){p=false;break;}if(p)return n;}}
function inv(a,p){let b=p,x=1,y=0;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[x,y]=[y,x-k*y];}return mod(x,p);}
function templates(q){
 const W=[3,4,q+5,q+4],C=[q+1,q+2,1,2,q+3];
 return [...W.map((_,f)=>[f,[]]),[1,[5]],...C.map((_,j)=>[3,C.slice(j)]),[3,[3,2,q+3]]]
   .map(([f,c])=>[c,W.map((_,j)=>W[(f+j)%4])]);
}
function missing(q,m,p,c,W){
 if(p===2)return 1;
 const S=2*(q+8),d=S%p?inv(S%p,p):0,L=m-c.length,B=Math.floor(L/4),R=L%4,I=[];
 function add(x,len){
  if(!len)return;
  const a=mod(d?mod(x,p)*d:x,p);if(!d)len=1;
  if(len>=p){I.push([0,p]);return;}
  I.push([a,Math.min(p,a+len)]);if(a+len>p)I.push([0,a+len-p]);
 }
 let z=0;add(z,1);for(const a of c){z+=a;add(z,1);}
 let u=z;for(const a of W){u+=a;add(u,B);}
 z+=B*S;for(let j=0;j<R;j++){z+=W[j];add(z,1);}
 I.sort((a,b)=>a[0]-b[0]);let end=0,used=0;
 for(const [a,b] of I){if(b>end){used+=b-Math.max(a,end);end=b;}}
 return p-used;
}
function ceiling(q){
 const p=first(q),P=primes(4*p+6),T=templates(q);let lo=9,hi=4*p+5;
 const ok=m=>T.some(([c,W])=>m>c.length&&P.every(r=>r>m+1||missing(q,m,r,c,W)>0));
 if(!ok(lo)||ok(hi))throw Error("bounds");
 while(hi-lo>1){const m=Math.floor((hi+lo)/2);if(ok(m))lo=m;else hi=m;}return lo;
}
const Q=primes(30000).filter(q=>q>=11&&q%3===1),P=primes(300);
let trials=0,best=0,peaks=[];
for(const q of Q){
 const m=ceiling(q);if(m>best){best=m;peaks.push([q,m]);}
 for(let i=1;P[i]<=m+2;i++){
  const G=Array.from({length:m+1},(_,j)=>(P[i+j+1]-P[i+j])/2),
      D=G.slice(1).map((x,j)=>Math.abs(x-G[j])),E=D.slice(1).map((x,j)=>Math.abs(x-D[j]));
  if(Math.max(...G)<=q+5&&E.every(x=>x>0&&x%q===0))throw Error("early");trials++;
 }
}
if(Q.length!==1609||trials!==7858||peaks.join("/")!=="13,15/67,16/307,18/937,28")throw Error("census");
```
