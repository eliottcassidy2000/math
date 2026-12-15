# Exact rainbow deficit for every odd binary circuit

The [Petersen cut](https://github.com/eliottcassidy2000/math/blob/0a47ff2f7bc689238f2b2d40cbbf32b2a8c8a381/research/rainbow-schur-fixed-color-petersen-cut.md) is the first case of a common formula, even in the punctured coset where the Cayley graph loses edge transitivity.

Let A be a single circuit of odd size m≥5 in V=F₂^D (so its only nonempty dependence is the sum of all m elements). Color A with one fixed color; color the remaining points with two other colors. The maximum number of rainbow Schur lines is

    (m−1)(2^(D−1)−m),

out of m(2^(D−1)−m) eligible lines, so the exact lost fraction is 1/m. For m=5 in its own span this is Petersen's 12/15; for m=7 the answer is 150/175; for m=9 it is 952/1071. This is a fixed-color model over a binary vector space, not the unrestricted interval rainbow Schur problem.

## Reduce to a cut, and keep the marked coset

The eligible lines are cut edges in the Cayley graph with generators A after deleting A; 0 is isolated. Each generator gives a matching of 2^(D−1) edges, and deletion costs exactly m edges from each matching since A is sum-free. The linear functional which is zero on one named generator and one on the other m−1 exists because m−1 is even; its cut achieves the stated result. To prove optimality off the marked span W, average the length-m odd cycle obtained by flipping the m generators once over translations and generator permutations. Each edge of the intact Cayley graph then has equal coverage, so at least 1/m of the edges are missed by any cut.

## The punctured span: balance the edge orbits instead

Set m=2k+1. Identify W with F₂^m modulo the all-ones vector. Each vertex has a unique short subset of size ≤k. Remove levels zero and one; the surviving edge orbit l<k joins levels l,l+1 and has size E_l=m binom(m−1,l). The top edges are between disjoint k-subsets, with E_k=(m/2)binom(m−1,k). Let E=Σ E_l=m(2^(m−2)−m), and c_l=m E_l/E be the desired expected orbit visits per cycle.

For each l in [2,k], build one type-l m-cycle by starting with an l-subset in the cube, alternating one up and one down step l times, then moving monotonically up to the complementary (m−l)-subset. Each up flip uses a previously unflipped nonmember of the initial subset; each down flip uses an initial member, so all m directions are used once. The quotient walk is a simple odd cycle, since no proper nonempty subset of directions sums to zero. It stays away from the deleted ball. For l<k its edge profile is 2l+2 visits to orbit l, two to every orbit strictly between l and k, and one to the top. Type k stays entirely in the top orbit.

Starting with S=0, for l=2,…,k−1 assign probability t_l=(c_l−2S)/(2l+2) and update S by adding t_l. Each t_l is positive: c_l increases strictly up to k−1, and immediately after a step 2S≤c_l. Assign the final probability t_k=1−S. Indeed each nontop cycle has m−1 nontop visits, so S=(m−c_k)/(m−1); c_k>1 because its unhalved binomial is the largest and there are only k−2 nontop orbits. This also covers k=2, with S=0. Randomly permute all m generator labels after choosing a type. The orbit targets now give the same inclusion probability m/E to every surviving edge. Every odd cycle misses at least one cut edge, proving the desired 1/m lower bound. Moreover every admissible length-m cycle can be given positive mass in such a distribution: the target is in the relative interior of the simplex of the type profiles, and a sufficiently small initial weight on all length-m cycles can be subtracted without leaving that simplex. Thus optimal cuts are exactly those missing one edge on every surviving length-m cycle.

The geometry is a flexible band of subset levels: the puncture removes a single symmetry orbit of vertices but leaves enough distinct odd-cycle profiles to restore uniform edge coverage. This is the ingredient absent if one just applies the intact graph's character bound to the punctured graph.

## Check

Exact rational orbit mixtures were tested through m=101.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1n)=>{let d=gcd(a,b);return [a/d,b/d];},add=([a,b],[c,d])=>Q(a*d+b*c,b*d),neg=([a,b])=>[-a,b],mul=([a,b],c)=>Q(a*c,b),div=([a,b],c)=>Q(a,b*c);
const C=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;};
let cases=0;
for(let m=5;m<=101;m+=2){const k=(m-1)/2,M=BigInt(m),E=M*(2n**BigInt(m-2)-M);let sum=Q(0n),top=Q(0n);
for(let l=2;l<k;l++){const n=Q(M*M*C(m-1,l),E),p=div(add(n,neg(mul(sum,2n))),BigInt(2*l+2));if(p[0]<=0n)throw Error('support');sum=add(sum,p);cases++;}
let last=add(Q(1n),neg(sum));if(last[0]<=0n)throw Error('top support');
top=add(sum,mul(last,M));if(add(top,neg(Q(M*M*C(m-1,k),2n*E)))[0])throw Error('top');
}console.log(cases);
```
