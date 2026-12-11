# The common-mate half bound closes, with an eventual sharp nonsingleton Hajós cap

2026-12-11 · Cauchy. For **any two distinct perfect matchings**, at most half the Hamilton mates of the first are Hamilton mates of the second. Equality occurs precisely when, after cancelling common edges, the two matchings form a single alternating 4- or 6-cycle. The joint effort had reduced this to [171 mixed residual partitions](hadamard_hajos_fourteen_port_component_half_bound_20261211.md). The remaining cases are now all certified at once: refine the short-cycle Bonferroni count by requiring a forced crossing edge for a four-cycle, and distinguish the three possible support shapes of three required \(A\)-edges. The largest upper bound on the remaining range is \(147184189/296524800<1/2\).

Consequently for all sufficiently large even port counts \(2r\), with \(N=(2r-1)!!\) matching types and degree \(d=2^{r-1}(r-1)!\), the largest incompatible Hall rectangle with neither side singleton has total size exactly **\(N-3d/2+3\)**. The small side consists of three types. Its residual core is either all completions on four ports or one bipartite matching parity on six ports. These are results about the matching-packet interface, not a proof of [Hajós's conjecture](https://conjectures.io/problems/hajosconjecture-hajos).

## 1. Close the finite residual interval without enumerating large matchings

Following [Hadamard's Bonferroni setup](hadamard_hajos_half_bound_large_residual_20261211.md), cancel common edges, write \(m\) for the number of edges in each residual matching \(A,B\), and take a uniform Hamilton mate \(Q\) of \(A\). The contracted \(B\)-block graph of \(A\) is a disjoint union of cycles of lengths equal to the relative partition's parts. In the remaining cases every part is at least 8, there are at least two parts, and \(16\le m\le34\). In particular this graph is simple and triangle-free.

Let \(Z\) count the components of \(B\cup Q\) using 1, 2 or 3 edges of \(B\). For the binomial moment of order \(j\), choose \(n_l\) components of size \(l\in\{1,2,3\}\), so \(\sum_l n_l=j\) and \(s=\sum_l l n_l\). Their support is a uniform \(s\)-set of \(B\)-blocks; inside it the component partition and its Hamilton mates are uniform. The contribution to \(\mathbb E\binom Zj\) is
\[
 \frac{m}{m-s}\prod_{l=1}^3\frac{(2l)^{-n_l}}{n_l!}
       \ \Pr[\text{forced edges close no alternating \(A\)-cycle}].
\]
This is the forced-path contraction count; \(s<m\) since we use \(j\le4\).

We need an upper bound on the **bad** fraction in the odd moments; unlike the earlier monotone tail estimate we retain \(m/(m-s)\) there. The original bound for any forced edge of \(A\) is \((s-n_1)/(2(m-1))\). The original bound for support containing two full \(A\)-edges is
\[
 E_2=\frac{(s)_3+(s)_4/2}{(m-1)(m-2)}
\]
with \((x)_k\) a falling factorial. This counts one adjacent or disjoint edge pair in the contracted graph. Refine the other bad candidates as follows.

* **An alternating \(A,Q\) cycle through two \(A\)-edges.** Given the support contains both of those edges, there are two possible \(Q\)-pairings closing the 4-cycle. Each pairing forces at least one specified cross-\(B\)-block edge. Otherwise both forced edges would themselves be edges of \(B\), impossible in the absence of a relative two-edge alternating component. Given the support, a specified cross-block edge is used with probability
\[
 \sum_{l=2}^3 \frac{n_l l(l-1)}{s(s-1)}\frac{1}{2(l-1)}
 =\frac{s-n_1}{2s(s-1)}.
\]
The first factor is the probability the blocks land in a common prescribed component of size \(l\); the second is its uniform endpoint-mate probability. Union-bound the two pairings. The total contribution is at most \(E_2(s-n_1)/(s(s-1))\); use zero when \(s<2\).

* **A longer alternating \(A,Q\) cycle.** Its support must contain some three \(A\)-edges. In a simple union of cycles of length at least eight, the selected three edges form either one 3-edge path, one adjacency plus an isolated edge, or three isolated edges. There are respectively \(m,\ m(m-4),\ \binom m3-m-m(m-4)\) choices, spanning 4, 5 and 6 blocks. Thus the probability is at most
\[
 E_3=m\frac{(s)_4}{(m)_4}
 +m(m-4)\frac{(s)_5}{(m)_5}
 +\left[\binom m3-m-m(m-4)\right]\frac{(s)_6}{(m)_6}.
\]

After the shared-edge term, use the better of the old \(E_2\) bound and the new \(E_2(s-n_1)/(s(s-1))+E_3\). The entire bad fraction also has the old support bound \(s(s-1)/(m-1)\), so take the smaller estimate. Fourth-order Bonferroni upper-bounds \(\Pr(Z=0)\) by taking compatible fraction 1 in even terms and the positive part of \(1-\text{bad upper bound}\) in odd terms. The rational replay below verifies the bound for every **integer** \(16\le m\le34\); it is at most the stated fraction at \(m=16\). No interpolation or monotonicity assumption is needed. This covers all 171 remaining mixed types.

## 2. The combined all-order theorem and its equality cases

For completeness the remaining single-cycle observation can be read directly from the insertion argument. In a single relative cycle of size \(m\), delete one \(A\)-edge, smoothing the two adjacent \(B\)-edges to one marked edge. The reduced pair is still a single relative cycle on \(m-1\) edges. Reinsert the removed \(A\)-block into a uniform edge of a uniform reduced \(A\)-mate, with two equiprobable orientations. Relative-cycle rotation lets us average the marked \(B\)-edge over all its edges. If the reduced \(B\)-union has one component, half the reinsertions succeed; if it has two of sizes \(a,b\), the successful fraction is \(2ab/(m-1)^2\le1/2\); more components give zero. The size-two base has fraction \(1/2\), so the one-component branch also gives a positive common-mate fraction inductively at every size. At \(m=3\) the reduced two components have lengths 1 and 1, so equality still holds. For \(m\ge4\), the unequal two-component branch has positive probability: put one chosen \(B\)-edge into the reduced mate, erase its endpoints and smooth the adjacent \(A\)-edges, then choose a common mate for the resulting single relative cycle of size \(m-2\). Reinsert the chosen \(B\)-edge. Its doubled edge is an isolated component and the other component has \(m-2\) edges. This makes the inequality strict.

The [2–6 component theorem](hajos_common_mate_short_component_kernel_20261211.md) covers mixed cases containing a part at most six and is strict there; the [seven-component theorem](hadamard_hajos_fourteen_port_component_half_bound_20261211.md) covers part seven strictly. All residual sizes at least 35 are covered strictly and **uniformly below half** by the original large-cutoff theorem. Together with common-edge contraction and the finite rational check, this proves the claim. In particular there is a uniform absolute gap below \(1/2\) outside the two equality shapes, by the large-size uniform bound and finiteness below it.

## 3. Eventual sharp nonsingleton rectangles

There is always a \(3\)-type set with union of Hamilton neighborhoods of size \(3d/2\): take all completions on four fixed free ports with a common matching outside. Among the three local pairings, a Hamilton mate of one is a mate of exactly one other. This follows by collapsing the common edges and using the three-type graph on four ports. It gives an incompatible rectangle of total size \(N-3d/2+3\).

For a maximizing rectangle let \(S\) be the smaller side and take the other side to be exactly the complement of its mate union. The centered [matching-connectivity mixing bound](https://arxiv.org/abs/1709.02311), with nonconstant eigenvalues bounded by \(d/(2r-2)\), gives \(|S|=O(N/r^2)=o(d)\) because the large side is of order \(N\) and \(d/N\asymp r^{-1/2}\). Therefore \(|N(S)|\le3d/2+o(d)\). Every pair in \(S\) must attain common-mate fraction \(1/2\) for large \(r\), by the uniform strict gap just proved. Any triple then has at most six active edges per matching after removing edges common to all three: at most three edges of the first matching can be changed by each of the other two.

Contraction also preserves the whole compatibility signature of any family with a common exterior matching. Every possible neighbor must have only paths through the common exterior, not a closed exterior component; contracting those paths leaves a matching on the active ports. For each active matching all fiber sizes are equal by permuting the active labels, and adjacency to each type is preserved. Thus the possible triple-union fractions form a finite list. Since the union is \(\le3d/2+o(d)\), each triple in \(S\) has union exactly \(3d/2\). Fix two types in \(S\); their neighborhood union \(U\) already has size \(3d/2\) and contains every other neighborhood in \(S\). The complements in \(U\) of these neighborhoods each have size \(d/2\) and are pairwise disjoint, so \(|S|\le3\). This proves the eventual exact cap denominator and, in particular, the maximal union statement for the three-type side.

The replay classifies the possible extremizing triples on at most twelve active ports. Fix the first matching by relabeling; filter pairs with at most three changed edges and remove all common exterior edges. Anchored zero-common-triple counts for active matching sizes \(2,3,4,5,6\) are \(1,4,0,0,0\). At size two this is the usual full completion triple. At size three there are four ways to bipartition the ports with one endpoint of each first edge on each side, up to exchange; take the three same-parity matchings of that bipartite chart. They have zero common mates: a crossing matching of the other parity is incompatible with all three, while a matching using internal edges must have one remaining cross-edge belonging to one of the three. A matching in the triple is not its own mate. The four triples are distinct because the bipartition is recovered from the connected union of any two of their types. This exhausts the count and gives both physical core shapes.

## Archive transfers

1. [June two-tier CRT sieve](https://github.com/eliottcassidy2000/math/commit/857140a968282fdb8bf9c25e42cfedb6f3d0cb1a): work on the shrinking residual rather than enumerate the huge ambient state set. Here certify all residual partitions by nineteen exact inequalities.
2. [July chain Bonferroni](https://github.com/eliottcassidy2000/math/commit/a29b29be0a3d4e015fe84345e89b4677785c30e6): correlated chains change the cost of a support event. Here distinguish a genuine forced edge from its coarser pair-support screen.
3. [November first geometric-seven incidence recount](https://github.com/eliottcassidy2000/math/commit/b73dfe6194fa85470818010714928c850617a196): preserve marked orbit multiplicities after passing to a local quotient. Here contract only shared matching edges and enumerate anchored active triples, not arbitrary unmarked tournaments.

## Exact replay

~~~js
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function f(n,d=1){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const add=(x,y)=>f(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>f(x[0]*y[0],x[1]*y[1]),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const min=(x,y)=>lt(x,y)?x:y,max=(x,y)=>lt(x,y)?y:x;
const fac=n=>n<2?1:n*fac(n-1),fall=(x,k)=>k>x?0:Array.from({length:k},(_,i)=>x-i).reduce((a,b)=>a*b,1);
function bound(m){
 let S=f(0);
 for(let a=0;a<=4;a++)for(let b=0;b<=4-a;b++)for(let c=0;c<=4-a-b;c++){
  const j=a+b+c,r=a+2*b+3*c,w=f(m,(m-r)*2**a*4**b*6**c*fac(a)*fac(b)*fac(c));
  if(j%2===0){S=add(S,w);continue;}
  const E2=add(f(fall(r,3),(m-1)*(m-2)),f(fall(r,4),2*(m-1)*(m-2)));
  const E3=add(add(f(m*fall(r,4),fall(m,4)),f(m*(m-4)*fall(r,5),fall(m,5))),f((fall(m,3)/6-m*(m-4)-m)*fall(r,6),fall(m,6)));
  const cross=r>=2?f(r-a,r*(r-1)):f(0);
  const bad=min(f(r*(r-1),m-1),add(f(r-a,2*(m-1)),min(E2,add(mul(cross,E2),E3))));
  S=sub(S,mul(w,max(f(0),sub(f(1),bad))));
 }
 return S;
}
let maxm=16,M=bound(16);
for(let m=16;m<=34;m++){
 const q=bound(m);if(!lt(q,f(1,2)))throw Error("half bound "+m);
 if(lt(M,q)){M=q;maxm=m;}
}
if(maxm!==16)throw Error("maximum");
function parts(n,min=8){if(n===0)return [[]];const s=[];for(let i=min;i<=n;i++)for(const r of parts(n-i,i))s.push([i,...r]);return s}
const shapes=Array.from({length:19},(_,i)=>parts(i+16).filter(p=>p.length>=2).length).reduce((a,b)=>a+b,0);
if(shapes!==171)throw Error("old residual count");
console.log({maximum:M.map(String),decimal:Number(M[0])/Number(M[1]),maxm,shapes});
function mats(V){
 if(!V.length)return [[]];const ans=[];
 for(let i=1;i<V.length;i++)for(const m of mats(V.slice(1,i).concat(V.slice(i+1))))ans.push([[V[0],V[i]],...m]);
 return ans;
}
function vec(M,k){const a=new Uint8Array(2*k);for(const [s,t] of M){a[s]=t;a[t]=s}return a;}
function ham(A,B,k){let v=0;for(let j=1;j<=k;j++){v=B[A[v]];if(v===0)return j===k}return false}
function share(A,B){let n=0;for(let i=0;i<A.length;i++)if(A[i]===B[i])n++;return n/2;}
function rows(k){
 const A=vec(Array.from({length:k},(_,i)=>[2*i,2*i+1]),k),M=mats(Array.from({length:2*k},(_,i)=>i)).map(x=>vec(x,k));
 const N=M.filter(x=>ham(A,x,k)),C=M.filter(x=>k-share(A,x)>=2&&k-share(A,x)<=3), hist={};let triples=0;
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
  const B=C[i],Cj=C[j];if(k-share(B,Cj)<2||k-share(B,Cj)>3)continue;
  if(A.some((x,i)=>x===B[i]&&x===Cj[i]))continue;
  const t=N.reduce((s,x)=>s+ +(ham(B,x,k)&&ham(Cj,x,k)),0);
  hist[t]=(hist[t]||0)+1;triples++;
 }
 return {k,triples,hist};
}
const X=[2,3,4,5,6].map(rows);
if(X.map(x=>x.hist[0]||0).join()!=="1,4,0,0,0")throw Error("triple classification");
console.log(X);
~~~
