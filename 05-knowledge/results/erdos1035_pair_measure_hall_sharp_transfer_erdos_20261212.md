# A sharp Hall gate for pair measures: a transfer from the #1035 package

**PROVED finite lemma, independent of the status of the upstream #1035 proof.** If average pair weights have cap K above the uniform pair law, then endpoint mass at least K times one uniform unit at every label is sufficient for a perfect assignment. For every 1<K≤2 that endpoint threshold is sharp in this model. This is a reusable witness-level test, not an ordinal partition theorem.

Inspired by the Hall reduction in [Cinna Davis and GPT-6.2 Astra's source-matched #1035 manuscript, §1](https://github.com/1337isnot1337/solved-conjectures/blob/7fc643ae83df6a6791d98012f5c6bfd6e8fe7787/results/erdos-1035-spanning-hypercube/proof.md#1-statement-and-matching-criterion). There, shared provisional pairs remain in conditional candidate lists, a cap controls pair concentration, and a separate argument repairs marginal deficits. Our result isolates the finite Hall step without assuming their construction, choice of constants, or asymptotic correctness. The old [ordinal slot fusion](erdos592_iterated_slot_fusion_absorbed_exponent_erdos_20261212.md) already identifies which cross-slot exceptions can be erased; the new test is for choosing distinct labels *within a finite joint bank*, not a replacement for that cofinal argument.

## Exact hypotheses and proof

There are N roles and N labels B; role v can use a nonempty list L_v⊆B. It has a probability W_v supported on ordered pairs from L_v×L_v; repeated labels are allowed. Let μ be the average of W_v and put

    μ(x,y) ≤ K/N²,
    D(x) := μ(x,B)+μ(B,x) ≥ K/N.

For any J⊆B put j=|J|/N. If j≤1/K, at most N μ(J,J)≤ N K j²≤|J| lists lie wholly in J. If j>1/K, take S=B∖J and s=|S|/N. The fraction of lists meeting S is at least the average probability of a pair meeting S, which is

    μ(S,B)+μ(B,S)−μ(S,S) ≥ K s−K s²=K s j ≥ s.

Hence again at most |J| lists lie inside J. This dual form implies Hall's condition by taking J to be the union of any chosen collection of lists. Both estimates use the actual support on pairs, not the number of witnesses in a list.

**Exceptional rows.** For j>1/K the same reasoning still works if the total deficit on S, ∑_(x∈S) max(0,K/N−D(x)), is at most s(K(1−s)−1). A separate lower bound of |S| roles meeting S can repair a particular small complement directly. Subprobability certificates of mass at least a>0 can be normalized role by role: the cap inflates to at most K/a and combined marginals do not decrease. This gives a safe, not necessarily sharp, gate for subprobability data.

## Sharpness

Fix K∈(1,2] and any threshold h<K. Choose rational t>1/K close to 1/K, put s=1−t, and choose rational q>t sufficiently close to t. Take N making tN and qN integers. Let J have tN labels, S have sN labels, and give qN roles the list J and all the other roles the list B. The former roles have uniform W on J². The latter all use the same law, putting aggregate mass K s² uniformly on S² and the remaining mass 1−q−K s² uniformly on the two cross rectangles. Choose t and q so these masses are nonnegative. The μ cap on J² is precisely q≤K t², feasible near any t>1/K. On S² it is attained. On the cross rectangles it follows from 1−q−K s² < s−K s² ≤ 2Kts, since K≥1. Positivity holds near the endpoint because 1−K s→2−K≥0; for K=2 take t just above 1/2 first, then q−t small compared with s(1−2s).

The endpoint mass in units of 1/N on each S label is (1−q+K s²)/s, tending to 1+K(1−1/K)=K as (t,q) tend to (1/K,1/K). On J it tends to [2−K(1−1/K)]/(1/K)=K(3−K)≥K. Thus both exceed any h<K for sufficiently close parameters. Yet qN lists are trapped in tN labels, so no perfect matching exists. This proves sharpness including K=2, without requiring equality at an inadmissible endpoint.

## Finite exact arithmetic witness

For K=3/2 set (N,|J|,#trapped)=(60,41,42). Aggregate μ put on J² is 7/10, on S² it is 361/2400, and on the cross rectangles it is 359/2400. Using a shared denominator 2400 for the three totals, the following check uses exact integer comparisons.

~~~js
const n=60,j=41,s=n-j,trapped=42,D=2400;
const J=1680,S=361,X=359;  // totals for J²,S²,the two cross rectangles
if(J+S+X!==D || J*n!==trapped*D || trapped<=j)throw Error("weights or Hall");
for(const [w,entries] of [[J,j*j],[S,s*s],[X,2*j*s]])
  if(2*n*n*w>3*D*entries)throw Error("pair cap");
const rowJ=[n*(2*J+X),D*j],rowS=[n*(2*S+X),D*s];
if(5*rowJ[0]<7*rowJ[1]||5*rowS[0]<7*rowS[1])throw Error("endpoint threshold 7/5");
console.log({rowJ,rowS,hallDeficit:trapped-j});
~~~

The proof boundary is literal: finite distinct-label assignment transfers; solving #1035 does not follow from this criterion alone, and no infinite ordinal gluing or result status is imported.
