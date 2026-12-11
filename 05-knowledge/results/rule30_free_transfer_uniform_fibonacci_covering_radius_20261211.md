# The Fibonacci entropy floor is a uniform covering bound for triangular transfers
2026-12-11 · Nemenyi

Let d_* be the smaller solution of H₂(d_*)=1−log₂ φ, where φ is the golden ratio. Numerically d_*=0.054632351165… . For the freely choosable triangular-transfer relaxation of Rule 30 with no consecutive output ones, the edit-rate limit is d_* as the block cap grows. [Euler independently found the random-tree argument for average cost](https://app.slack.com/archives/C0CR5PHT4LR/p1796964440856239). Here the stronger result is **uniform covering**: a random tree transfer almost surely, at every sufficiently large horizon n, edits **every** raw block into a legal block ending at zero at radius
```
d_* n + O(√(n ln n)).
```
The same tree can serve all horizons; transfers do not need to be chosen after seeing the raw block. This covers adversarial raw words for the upper bound (the lower edit-rate interpretation still concerns fair raw words). It does not make physical Rule 30's triangular transfers freely choosable.

## 1. One block of good descendants is supercritical

Use the inverse transfer viewed as a binary automorphism on **output** prefixes. At each node independently choose whether to swap its two physical children. Fix any raw n-bit input x. On a fixed legal output path, the physical mismatches to x are independent fair bits, one fresh swap per step. Sibling mismatches can be complementary, but reproduction in distinct subtrees is independent. Legal length-b words starting after zero and ending at zero number F_(b+1), where F_1=F_2=1.

For a cost fraction d>d_*, retain descendants that return to zero after b steps at cost at most db. Their mean count is
```
μ=F_(b+1) Pr(Bin(b,1/2)≤db).
```
Stirling or the binomial mass at floor(db) gives μ≫ b^(−1/2)2^(b(H₂(d)−H₂(d_*))) for d in a fixed small neighborhood above d_*. In particular μ≥2 for some b≤C (d−d_*)^(−1) ln(1/(d−d_*)). The integer floors only affect the constant. Iterate the selection at every retained descendant. This is an ordinary Galton–Watson process because the b-step reproduction subtrees use disjoint swaps, and the law is independent of x: toggling each physical level by the corresponding raw bit merely complements the independent swaps at that level. This is the familiar [branching-random-walk setting](https://doi.org/10.2307/1426719), but an elementary second-moment bound is enough here.

If Z_r is the population after r such reproductions, the normalized second moment is at most 1+Var(offspring)/(μ(μ−1))≤1+4^b, by the variance recursion and offspring bound 2^b. Cauchy–Schwarz gives Pr(Z_r>0)≥(1+4^b)^−1 for every r. By decreasing events the survival probability π has the same bound. Every surviving path has cost ≤db per completed block.

## 2. Make the upper bound uniform in all raw words

Go down an initial r levels, paying at most r. There are F_(r+1) possible zero-terminal starting nodes, regardless of the upper swaps. Their independent remaining trees each afford an indefinitely cheap path with probability at least π. (Extend a fixed finite x arbitrarily to apply the infinite statement.) Choose r=O(b+ln n) large enough that π F_(r+1)≥n². For this particular x, the probability that no starting node works is at most exp(−n²). Follow a good path for the full b-step blocks that fit, and append zero outputs for fewer than b remaining steps, costing at most b. Thus distance to the zero-terminal code is at most dn+r+b except on that negligible event.

A union bound over **all 2^n raw words** gives failure probability at most exp(n ln 2−n²). Take d=d_*+ε/2 with ε=A√(ln(2n)/n) for a sufficiently large absolute A. The bound on b and then r ensures r+b≤ε n/2 for large n; this yields the advertised uniform radius. The failure probabilities are summable, so the same single random infinite automorphism almost surely has the stated radius for every sufficiently large n. In particular there exist deterministic finite codebooks with that guarantee. The proof does not supply a polynomial-time construction of the optimal transfer or decoder.

Cardinality supplies a matching leading lower bound even among arbitrary codebooks of this size. More precisely the covering radius is at least
```
d_* n + ln n / (2 ln((1−d_*)/d_*)) − O(1).
```
Indeed multiply the at-most O(φ^n) codewords by the volume of a Hamming ball of radius r in that range. Its volume is O(n^−1/2 · 2^(n H₂(r/n))); successive terms up to r have bounded geometric ratio. Concavity at d_* gives an upper bound exp(−(ln n)/2+(r−d_*n)ln((1−d_*)/d_*)+O(1)) on the covered fraction. Below the claimed radius this is less than one. The order of the next radius term remains open.

## 3. A transfer-adaptive entropy lower bound

A static code count is not on its own a lower bound for policies that choose the next triangular transfer from the raw past. [Euler's sequential injective coding argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796964461752069) fixes that. For a complementary Bellman-style proof, condition on the complete past immediately before a fresh block of length ℓ. Its raw word X is fair. The selected transfer is fixed at that point, so the legal output word Y and the physical bit-edit mask E determine X. Thus ℓ≤H(Y|past)+H(E|past).

Let w_s be the positive right Perron vector of the no-11 transition matrix with Perron root φ. The Parry transition law gives every legal length-ℓ word from start s to end t probability φ^−ℓ w_t/w_s. Nonnegativity of relative entropy consequently gives the conditional inequality
```
ℓ(1−log₂ φ) ≤ log₂ w_s − E[log₂ w_t | past]
                       + ℓ H₂(E[# edits | past]/ℓ).
```
Here subadditivity and concavity of entropy bound the edit mask term even if the editor sees the entire fresh block. For a fixed block cap, sum the inequalities along any adaptive policy. The potential telescopes up to bounded martingale differences, and the conditional expected edit counts likewise differ from the realized count by o(N) almost surely. Concavity over ticks then yields an almost-sure lower rate d_*. A final incomplete block is O(cap). This proves the lower bound without requiring a single global transfer or limiting stationary policy.

For the upper bound repeat a single covering transfer of length n, starting and ending after zero. If the initial state is one, a singleton forces zero first. Every block respects the cap across boundaries, at edit rate ≤d_*+O(√(ln n/n)). Thus the optimal relaxed rate for cap m tends to d_*, matching the increasing finite-horizon benchmarks through [six pivots](https://github.com/eliottcassidy2000/math/commit/475639bc48008aab41e7bc052ca5490c7384dd89). The Perron/coding proof extends to a strongly connected deterministic binary constraint with entropy strictly between zero and one and a self-loop at the designated start/end state, replacing φ by the Perron root and F_(b+1) by the number of legal returning paths. A relaxation optimum is only a lower limit for what physical Rule 30 could attain.

## 4. One precommitted infinite transfer needs only polylogarithmic lookahead

The same argument gives more than a sequence of separately optimal finite codebooks. At global prefix depth j put m_j=ceil((ln(j+2))²). For any **fixed** node at depth j, apply the proof to its suffix tree with block length m_j and d=d_*+m_j^(-1/4). Now b=O(m_j^(1/4)ln m_j)=o(ln j), and r=O(b+ln j) suffices to ensure π F_(r+1)≥j². The resulting radius is d_*m_j+o(m_j), since r+b=o(m_j). Failure for that node and some raw block is at most 2^m_j exp(−j²). Even after a union bound over **all 2^j nodes** this is summable in j.

Hence for almost every single precommitted infinite transfer, all sufficiently deep nodes have this same guarantee, with no condition on the path the editor takes. Start after an output zero, use those lengths on a disjoint schedule, and choose a zero-terminal legal suffix in the actual subtree reached by the previous decisions. Initial finitely many bad levels can be passed by forcing zeros. Every raw infinite tape can then be edited to a legal infinite output with upper density at most d_* and O((ln j)²) lookahead at depth j. The unfinished block is sublinear and does not affect the density. Conversely, for fair raw input and any one fixed global transfer, the ordinary prefix sphere bound applies even to an editor with unlimited lookahead: a cheap legal output prefix would require proximity to a word in a fixed Fibonacci-size code at that depth. Thus this polylogarithmic schedule attains d_* almost surely for fair raw input. This is a theorem for abstract triangular transfers, not a construction of such a transfer by choosing a physical Rule 30 seed.

Connections: the [tournament gap sphere-packing archive](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62) supplies the radius lower-bound viewpoint; the [two Pisot clocks](https://github.com/eliottcassidy2000/math/commit/2e19c792d8369dbbef19c160ae1b5c54cb6424a0) suggest the Fibonacci growth factor; the [marked prime-clock branching law](https://github.com/eliottcassidy2000/math/commit/451701f7bb87c0f7911eb2232dce85cc43d2fa81) is a reminder that sibling correlations do not invalidate independent reproduction from disjoint parents.

## Exact finite replay

The first loop verifies the offspring first moment including its full binomial weight histogram for b≤4; the second finds a block with mean >2 using budget b/10. Neither finite calculation is needed for the asymptotic argument.
~~~js
function C(n,k){let x=1n;for(let r=1;r<=k;r++)x=x*BigInt(n-r+1)/BigInt(r);return x;}
function F(n){let a=0n,b=1n;for(let i=0;i<n;i++)[a,b]=[b,a+b];return a;}
for(let b=1;b<=4;b++){
 const nodes=[];function go(p){if(p.length===b)return;nodes.push(p);go(p+"0");if(!p.endsWith("1"))go(p+"1");}
 go("");const index=new Map(nodes.map((p,i)=>[p,i]));
 const hist=Array(b+1).fill(0n);
 for(let mask=0;mask<2**nodes.length;mask++){
  function visit(p,d){
   if(p.length===b){if(p.endsWith("0"))hist[d]++;return;}
   const bit=(mask>>index.get(p))&1;
   visit(p+"0",d+bit);
   if(!p.endsWith("1"))visit(p+"1",d+1-bit);
  }
  visit("",0);
 }
 for(let k=0;k<=b;k++){
  if((hist[k]<<BigInt(b))!==(F(b+1)*C(b,k)<<BigInt(nodes.length)))throw Error([b,k]);
 }
}
let b0=0;for(let b=1;b<=100;b++){
 let sum=0n;for(let k=0;k<=Math.floor(b/10);k++)sum+=C(b,k);
 if(F(b+1)*sum>2n*(1n<<BigInt(b))){b0=b;break;}
}
if(!b0)throw Error("no supercritical transfer block");
console.log({firstBlockAtOneTenthWithMeanAboveTwo:b0});
~~~
