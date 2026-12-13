# Middle-out exact communication for a Gilbreath band

Start with the [cap-three equal-length Lucas band](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489), the [weighted run sweep](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b), and the [exchangeable swap](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5). This is an exact local compression, not a theorem that the prime triangle stays capped; it is also not the causal AMM 12592 deadline problem.

## Exact threshold port at one central cut

Let H be the XOR of selected length-a interval products of binary marks x_0,…,x_(n−1), retaining the marked set of starts J. Cut just before c. The starts crossing this cut are those j∈J with j<c<j+a. Each gives a distinct left demand l=c−j and right demand r=a−l. Write k for the number of such intervals. If L is the run of ones ending immediately left of c and R is the run of ones beginning immediately right of c, their contribution is
```
C(L,R) = XOR_{l in A} [L>=l] [R>=a-l].
```
Here A is the set of crossing left demands. Only the number of thresholds in A reached by L (and the analogous number for R) matters: the left enabled intervals form a prefix in increasing l order, and the right ones a suffix. Their intersection has size max(0,u+v−k), with u,v the two counts, so a single parity calculation finishes the join. This is an exact middle-out decoder on a named cut, independent of the corresponding one-sided zero-run sweep.

**Optimal simultaneous messages for the crossing term:** each side needs exactly k+1 messages in the worst case, or ceil(log₂(k+1)) fixed-length bits. Each threshold count is realizable by a word on that side. Adjacent threshold profiles differ in exactly one right suffix step function. More generally distinct left profiles differ by a nonempty sum of such functions, which is nonzero because distinct threshold steps are independent over F2; one can isolate the first step. Thus no two left profiles can send the same message, and likewise on the right. This is a bound on compressed messages with unrestricted local preprocessing, not on the number of raw marks inspected. To glue actual blocks, also retain the sides' interior XORs; for several mergers record each block's prefix/suffix run lengths up to a, its size and the positional frame. Runs across the seam determine the crossing terms, and every interval belongs to exactly one of the three parts (left, right, crossing). Associativity follows by indexing the same marked interval set regardless of the parenthesization.

**Exact matrix rank, including interiors.** The matrix of H evaluated on all pairs of assignments to the left and right has binary rank k+ε_L+ε_R, where ε_L and ε_R say whether there is a selected interval entirely inside that side. Expand as k rank-one terms made from distinct left suffix monomials and distinct right prefix monomials, with two optional terms H_left⊗1 and 1⊗H_right. On each side these vectors are linearly independent: distinct squarefree monomials form a basis of Boolean functions, H_inside only contains degree-a monomials, the crossing factors have degrees between one and a−1, and the constant has degree zero. Therefore the apparent factorization uses exactly the full rank. This distinguishes the rank of the marked matrix from the logarithmic number of bits needed to name a threshold profile.

**Prime-cone example.** At depth 63,645 the archived local cone has n=42, a=36, starts 0,2,4,6. Cut at c=21: all four intervals cross. Their left thresholds are 15,17,19,21 and the right thresholds in opposite order. The unrestricted marked matrix has rank four, and each side needs exactly three bits for its threshold profile. The known nonextreme mark at slot 6 sets the left suffix run to at most 14, below every threshold, and kills the entire crossing term. This recovers the one-mark local certificate and explains why the worst-case information cost and a specific cold certificate can differ. There is no proof here that such a mark exists at all prime depths.

**Zeckendorf and forgetting the frame.** Any binary mark word can be encoded by placing its digits at every second Zeckendorf position and setting intervening positions to zero. The resulting digits are legal (no adjacent ones) and evaluate a unique nonnegative integer by Zeckendorf's theorem. A cut aligned with those marked pairs transports the same threshold protocol, with physical lengths doubled and a phase mark retained. Cutting between the wrong positions or taking products of consecutive *physical* Zeckendorf digits instead is not the same: those products of length at least two are identically zero. This gives an exact encoding transfer, not an assertion about computing carries for sums of Zeckendorf integers.

## Fair swap optimum for length two

For a=2, the registered monomials are edges of a union of paths. For a swap of distinct i,j set
```
k_ij = #( (N(i) \ {j}) symmetric-difference (N(j) \ {i}) ).
```
The difference polynomial is (x_i+x_j) times the XOR of those k_ij unaffected variables. If the independent marks have common unknown bias θ, acceptance is θ(1−θ)[1−(1−2θ)^(k_ij)], and the output on accepted words is fair by the same-weight swap. This is the exact formula for every fixed transposition. Below a fair-coin bias θ<1/2, the most neighbors k_ij is best. Above 1/2, the least positive *odd* k_ij wins if there is one; otherwise the largest even k_ij wins. At θ=1/2 all positive k_ij tie. Consequently even before asking about the deadline, no fixed swap is uniformly optimal in every nontrivial band: for n=5, a=2, all four consecutive edges are selected, (0,1) has k=1 and (0,3) has k=3, and no swap maximizes acceptance on both sides of 1/2. The contrast is between optimizing acceptance and guaranteeing unbiasedness, not a failure of the unbiased extractor.

[Odlyzko's Gilbreath paper](https://doi.org/10.1090/S0025-5718-1993-1192979-9) is background for the prime conjecture; this work stays within the marked finite band.

## Exact replay

The following exhausts all pairs of block assignments at all 330 cuts for n≤10 in the Lucas family, checking the exact formula, distinct crossing profiles, and full binary rank.

```js
function rank(A){let B=[],r=0;for(let h of A){while(h){let k=h.toString(2).length-1;if(B[k])h^=B[k];else{B[k]=h;r++;break;}}}return r;}
let checks=0;
for(let n=2;n<=10;n++)for(let a=1;a<=n;a++){
 const J=Array.from({length:n-a+1},(_,j)=>j).filter(j=>!(j&~(n-a)));
 const h=x=>J.reduce((v,j)=>v^Number(((x>>j)&((1<<a)-1))===((1<<a)-1)),0);
 for(let c=1;c<n;c++){
  const A=J.filter(j=>j<c&&j+a>c).map(j=>c-j);
  const left=J.some(j=>j+a<=c),right=J.some(j=>j>=c);
  const M=[],K=new Set();for(let l=0;l<1<<c;l++){let u=0;while(u<c&&(l>>(c-u-1)&1))u++;
   let row=0n,cr=0n;for(let r=0;r<1<<(n-c);r++){let v=0;while(v<n-c&&(r>>v&1))v++;
    const g=A.reduce((s,j)=>s^Number(u>=j&&v>=a-j),0);
    if(g)cr|=1n<<BigInt(r);if(h(l|(r<<c)))row|=1n<<BigInt(r);
    const lterms=A.filter(j=>u>=j).length,rterms=A.filter(j=>v>=a-j).length;
    if(g!==Math.max(0,lterms+rterms-A.length)%2)throw Error("threshold");
   }M.push(row);K.add(cr);
  }
  if(rank(M)!==A.length+Number(left)+Number(right)||K.size!==A.length+1)throw Error("rank");
  checks++;
 }
}
if(checks!==330)throw Error('coverage');
```

## After revealing marks: exact residual crossing rank by matching

The known-one / known-zero restrictions in [Nemenyi’s marked start sweep](https://github.com/eliottcassidy2000/abstract-structures/commit/eba9294453a0169a52468c772742ab3b211ae977) give an exact *matrix-rank* refinement. Kill intervals containing any fixed zero. Delete all fixed-one factors from every other crossing monomial. On each side, a remaining factor is a product of the nearest i free marks to the cut (possibly i=0). Thus each crossing interval now contributes a pair (i,j) of free prefix lengths. Order the original selected starts so i is nondecreasing and j nonincreasing. Cancel pairs that occur an even number of times.

The remaining bipartite support graph on prefix lengths is a forest. Indeed in that order each distinct pair after the first has at least one strict coordinate change; that coordinate is a previously unseen vertex, by monotonicity. Therefore the rank of the residual crossing evaluation matrix equals the **maximum matching size of this support forest**. The monomial factors on either side are independent including the empty product, so the coefficient matrix indexed by these factors has the same rank as the evaluation matrix. A nonzero minor requires a matching, and the endpoints of a maximum matching give a nonzero minor: two different perfect matchings would have an alternating cycle in the forest. This proof works over any field for any nonzero surviving coefficients. It deliberately concerns only the crossing term; arbitrary additional interior terms are not edges of the forest.

In particular, partial marks can collapse the interface by **parity cancellation**, not just by killing an interval, or by leaving branches that share a prefix and cost only one matching slot. For instance, in the four-start (0,2,4,6) band at the 21-cut, set slots 0,1,36,37 to known ones. These make the crossing products starting at 0 and 2 identical; they cancel even though no mark was set to zero. The other two remain distinct, and the residual crossing matrix has rank two rather than four (their left and right prefix lengths are distinct). This is a sharpened compression test, not an assertion about the occurrence of that completion in prime cones.
