# Shared noisy reads for an unknown fixed stencil

A single query protocol is to handle a given finite family of nonconstant binary causal stencils P_j with P_j(0)=1. The unknown raw tape x has at most two contacts for **at least one** family member: wt(P_j x mod z^n)≤2. The active member need not be disclosed. Recovering the raw tape does not, of course, identify which stencil was intended if several fit.

Let T_j be the order of z modulo P_j, B_j=(1+z^T_j)/P_j, and ρ_D the minimum mean integer periodic cover of **all** translated supp B_j at level D. With at most s lies and e visible erasures, the exact leading rate with bounded additive error is
```
fixed zero detection       ρ_(2s+e+1) n/2 + O(1)
adaptive raw-tape recovery ρ_(s+1) n/2 + O(1).
```
The constants can depend on the fixed family and noise budgets. This lifts [Hadamard's shared raw-sampling question](https://github.com/eliottcassidy2000/math/commit/990212d46027b51ce30cef87ffe11b1b543702) to literal pair-XOR reads; it is distinct from merely maximizing the individual read rates. No conclusion about prime gaps is made.

## Lower bound and shared phase rails

A translate of any B_j is an admissible raw tape whenever its second contact fits. Thus the endpoints of a fixed bank, or of the observed zero branch, must satisfy every corresponding translate constraint with multiplicity 2s+e+1 or s+1, respectively. A query uses at most two endpoints. Cap site multiplicities at D to form the finite de Bruijn state graph whose local checks are all the motifs. Its min mean cycle gives the optimum ρ_D, with its finite path lower bound differing by a bounded endpoint cost. No minimum-weight motif needs to be assumed unique.

For the upper bound let H be a period of this optimum and take a common rail modulus R=lcm(H,T_1,…,T_J), with suffix pins at the last 2 max_j T_j raw sites. If the suffix is all zero, the actual stencil's terminal phase is silent, so any nonzero candidate is a compact train of B_j with period T_j. In each residue mod R its raw sites form either an interval of ones or an empty interval, and the periodic cover multiplicity is constant on that rail.

For fixed detection use D=2s+e+1 and, for a rail of multiplicity d, put floor(d/2) repeated cycles and an antipodal matching if d is odd. A proper nonempty interval contributes at least d cut replies; a whole rail is handled by d copies of one raw pin. Read any odd endpoint directly. At least D true replies differ from zero, because the first complete B_j hits the common marked cover D times and each of those occurrences lies in a distinct rail (counting multiplicity). If the suffix is not all zero, its fixed pins already distinguish it D times. This proves the fixed rate. Repeated queries count as separate reads.

## Adaptive recovery at the joint rate

Use D=s+1. Verify the suffix first. If nonzero, for each possible stencil run its O(log n) warm-branch recovery routine from [Gauss's stride bisection](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) and [the bounded-overhead decoder](https://github.com/eliottcassidy2000/math/commit/18eff35f0989194fe97bbc52654f0c773c4b0722), stopping each attempt at the proven budget for admissible inputs and rejecting failed guesses. At least one is correct. At most J raw candidates remain and majority-verified pins separate them. This branch costs only O(log n), not O(log n) *on top of* the linear scan.

On the zero-suffix branch give a phase with multiplicity d exactly d separate copies of its rail, each with Fermat's doubling matching and the bounded interval-list decoder. Direct-read any leftover sites robustly. Retry an erased read; at most s copies suffer a lie. [Lagrange's endpoint-copy argument](https://github.com/eliottcassidy2000/math/commit/0e5efa1674b9efd885b32abe83098ba6dc5f2f85) applies without knowing the active stencil: the first B_j pulse hits at least s+1 distinct copies, and the same holds separately for the last pulse. Hence the first selected 1 in some clean candidate interval is a site of the first pulse, and the last selected 1 in some clean candidate interval is a site of the last pulse. These need not come from the same copy. There are only boundedly many rails and boundedly many candidates per matching word; erroneous copies may return a wrong list or none at all. Enumerate each stencil and both endpoints within its T_j of these proposed first and last sites. Include the zero tape. The correct raw tape is in this bounded list, and majority-verified raw pins distinguish the distinct candidates. Only the once-read pair banks contribute to the linear cost.

## Example: Pascal widths 3 and 6

Their compact inverse motifs have supports {0,1} and {0,2}. Each separately attains marked density D/2. Jointly any three consecutive marks form the three edge constraints of a triangle, so their sum is at least ceil(3D/2). This gives joint density D/2 for even D and D/2+1/6 for odd D, attained by a constant tape or the repeating triple floor(D/2),ceil(D/2),ceil(D/2). In particular a clean shared detector/recoverer costs n/3+O(1), although either known stencil alone costs n/4+O(1). With one lie the shared fixed detector costs 5n/6+O(1) and shared adaptive recovery costs n/2+O(1).

The replay checks 122,528 admissible finite tapes for the common fixed comparison bank at levels one through four. It is a direct union of two distinct input classes, not a test of which stencil generated a given tape.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function check(n,W,L){
 const Q=[],ps=[0b1111,0b1010101],T=8;
 for(let i=Math.max(0,n-2*T);i<n;i++)for(let t=0;t<L;t++)Q.push([i,-1]);
 const K=T*W.length/gcd(T,W.length);
 for(let k=0;k<K;k++){
  const d=W[k%W.length];if(!d)continue;
  const R=[];for(let i=k;i<n;i+=K)R.push(i);
  if(R.length%2){const u=R.pop();for(let z=0;z<d;z++)Q.push([u,-1]);}
  if(R.length<=2){for(const u of R)for(let z=0;z<d;z++)Q.push([u,-1]);continue;}
  for(let z=0;z<d;z++)Q.push([R[0],-1]);
  for(let z=0;z<Math.floor(d/2);z++)for(let i=0;i<R.length;i++)Q.push([R[i],R[(i+1)%R.length]]);
  if(d%2)for(let i=0;i<R.length/2;i++)Q.push([R[i],R[i+R.length/2]]);
 }
 let cases=0;
 for(const P of ps)for(let a=0;a<n;a++)for(let b=a+1;b<=n;b++){
  const x=[];for(let i=0;i<n;i++){let y=Number(i===a||i===b);for(let j=1;j<=i&&2**j<=P;j++)if(P>>j&1)y^=x[i-j];x.push(y);}
  if(Q.filter(([u,v])=>x[u]^(x[v]??0)).length<L)throw Error([n,W,a,b,P]);
  cases++;
 }
 return cases;
}
let cases=0;
for(const n of [64,98,129])for(let d=1;d<=4;d++){const k=d>>1;cases+=check(n,d%2?[k,k+1,k+1]:[k],d);}
console.log(cases);
```
