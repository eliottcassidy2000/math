# High-bit extinction in a random ternary Gilbreath tail has a dyadic signature

This is a **synthetic baseline**, not a randomness hypothesis on primes. Begin with n independent cells x in {0,1,2}. Each is odd with probability p∈(0,1); conditional on being even, it equals 2 with probability r∈(0,1), independently. Write z=1−p and α=(1−r)²+r². Under forward absolute differences, let T_n be the first row with no 2 (the empty row is allowed). The [even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md) implies that a 2 at depth t lives entirely in an original even run. Within that run the 2 marks evolve by the binary difference operator D=I+S.

**Fair upper bits.** For fixed odd/even mask with even-run lengths L_i, at r=1/2 the exact conditional formula is
```
P(T_n ≤ t | odd/even mask) = 2^(−Σ_i max(L_i−t,0)).
```
Each binary stencil has coefficient 1 at its outside endpoint, so the map from L_i input bits to L_i−t outputs is onto and the fair outputs are uniform. Different runs are independent.

**Dyadic effect for biased upper bits.** Suppose t,n tend to infinity with n z^(t+1)→λ in (0,∞). Along t=P=2^k or t=P−1, respectively,
```
lim P(T_n ≤ t) = exp(−p λ C)
 C at t=P:     (1−α)/(1−z α)
 C at t=P−1:   1 − p/[2(1−z α)]
```
The prefactors differ by p(α−1/2)/(1−z α), positive for r≠1/2. Thus, after factoring out the usual lattice scaling n z^(t+1), the largest high-bit lifetime still detects the form of the Pascal stencil. For fair high bits the same limit holds along **all** depths with C=1/(2−z).

## Proof of the biased law

Fix an even run of length t+j with j≥1, and ask whether every depth-t output there is zero. When t=P, D^P=I+S^P. For j≤P the j observed pairs are disjoint, so all j outputs vanish with probability α^j.

At t=P−1, the stencil reads the parity of a block of P consecutive bits. All j outputs vanish iff the first output vanishes and each successive difference vanishes. These j−1 differences are equalities on disjoint pairs (i,i+P). For j≤P each of those pairs shares exactly one bit with the first window, whose P−j+1 other bits are untouched. The probability of equality with a sign on its left bit is (1−r)²−r²=1−2r. The signed parity expectation from the untouched bits is (1−2r)^(P−j+1). Therefore the joint probability is exactly [α^(j−1)+(1−2r)^P]/2. The contribution from j>P is negligible in the next geometric sum.

Between consecutive odd locations the even-run length L is geometric: P(L=l)=p z^l. Independent complete runs have independent lengths and marks. If A_t(j) is the just-computed probability of zero on a run of length t+j, the chance of a run staying active at depth t is
```
a_t = z^(t+1) Σ_(j≥1) p z^(j−1) [1−A_t(j)].
```
Dominated convergence gives the displayed prefactors. In the fair case A_t(j)=2^(−j) for every t, and the prefactor is exact even before taking a limit. For an arbitrary fixed s≥0, at t=P+s the same argument replaces A_t(j) by the probability that D^s annihilates j+s independent Bernoulli bits with parameter 1−α: for large P the two windows used by I+S^P do not overlap. This gives an explicit series for each fixed dyadic offset.

In the length-n segment the number of complete runs divided by n tends in probability to p. Disregard the two boundary runs, each active only if it contains at least t+1 even cells, an O(z^(t+1)) event. Sandwich the complete-run count between floor((p−δ)n) and ceil((p+δ)n) with probability tending to one. The absence probability for the first k complete runs is (1−a_t)^k, irrespective of how the random number of runs depends on their lengths. Let δ decrease to zero. This proves the two limiting laws. It does not model the distribution of actual prime gaps or improve a bound on the prime-2 wall.

## Finite-stencil replay

```js

function prob0(t,j,r){
 const n=t+j;let out=0;
 for(let m=0;m<2**n;m++){
   let row=Array.from({length:n},(_,i)=>(m>>i)&1);
   const w=row.reduce((a,b)=>a+b,0);
   for(let k=0;k<t;k++)row=row.slice(1).map((b,i)=>b^row[i]);
   if(!row.some(Boolean))out+=r**w*(1-r)**(n-w);
 }
 return out;
}
for(const r of [0.15,0.27,0.5,0.8]){
 const a=r*r+(1-r)**2, d=(1-r)**2-r*r;
 for(const P of [2,4,8])for(let j=1;j<=P;j++){
   const tests=[[P,a**j],[P-1,(a**(j-1)+d**(j-1)*(1-2*r)**(P-j+1))/2]];
   for(const [t,target] of tests)if(Math.abs(prob0(t,j,r)-target)>1e-10)throw Error([r,P,j,t]);
 }
}

```
