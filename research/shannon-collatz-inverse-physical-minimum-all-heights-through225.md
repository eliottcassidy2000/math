# Collatz inverse cost clock: least-exponent physical optimum at all targets through 225 reverse odds

This extends Kaczynski's linear ternary min-plus clock (00ddd4951cfe0d33a4668529c8c97e02cdd0b520). No probabilistic assumption or claim of general Collatz descent. The existing threshold v>=2((3/2)^h-1) is unnecessary at all depths h<=225: for any positive target v>=3 admitting h legal reverse odd moves, the minimum-total-exponent path with greatest carry is the true physical minimum. Targets v=1,2 have explicit source1 for every h>=1 and can be special-cased.

## Product receipt instead of a huge affine-error bound
Write v_0=v, v_j=(2^{a_j} v_{j-1}-1)/3, a_j>=1 integral, total e=sum a_j. Then exactly
 v_h=(2^e/3^h) v * prod_{j=1}^h [3v_j/(3v_j+1)].
This is not the false doubling-(x+1) bound. If v>=3 every v_j is odd >=3 (a source1 requires 2^a v_prev=4). Each intermediate v_j, j<h, is nonzero mod3 to permit the next odd reverse move, hence is one of 5,7,11,13,... (odd units). The final v_h may be 3 mod6, so its factor is >=9/10.

A repeat of an intermediate odd value w gives an accelerated forward Collatz cycle containing w: between odd states the exponent a_j is uniquely v2(3v_j+1), since v_{j-1} odd. Thus a finite exact certificate that w's forward shortcut orbit reaches 1 forbids repeats of w in this reverse path (which stays >=3). No conjecture about other values is used.

Let b_1<b_2<... be the odd units >=5. If every b_i up to b_{h-1} has a forward descent-to-1 certificate, then those particular small values occur at most once. All remaining intermediate values exceed b_{h-1}; hence, even if those large values repeat, the product of the h-1 intermediate factors is at least prod_{i=1}^{h-1} 3 b_i/(3 b_i+1). In particular set
 P_h=(9/10) prod_{i=1}^{h-1} [3b_i/(3b_i+1)].
Through h=225 the exact rational P_h>1/2; at h226 this particular product crosses below 1/2. This cutoff uses only b_224=673 and a tiny exact forward replay, not a generalized Collatz theorem.

For any e>=g+1 (g is least exponent from the residue clock), source >=(2^{g+1}/3^h)v P_h >(2^g/3^h)v. A least-exponent path always gives source strictly less than (2^g/3^h)v, and its maximal actual carry selects the smallest. Thus no extra exponent can improve it at h<=225, independently of v. For v=1, repeat a=2; for v=2, use a=1 to reach1 then a=2. Source1 is the physical minimum, without claiming the least exponent necessarily realizes it for these two special targets.

## Exact replay
```js
let num=9n,den=10n,h=1,lastGoodValue=0;
for(let b=5;;b+=2)if(b%3){
 num*=3n*BigInt(b);den*=3n*BigInt(b)+1n;h++;
 if(2n*num<den){
  if(h!==226||lastGoodValue!==673)throw Error("cutoff");
  break
 }
 lastGoodValue=b;
}
let maxSteps=0,maxHeight=0n;
for(let b=5;b<=lastGoodValue;b+=2)if(b%3){
 let x=BigInt(b),steps=0;
 while(x!==1n){
  if(x>maxHeight)maxHeight=x;
  x=(x%2n?3n*x+1n:x)/2n;
  if(++steps>10000)throw Error("no certificate");
 }
 maxSteps=Math.max(steps,maxSteps)
}
if(maxSteps!==92||maxHeight!==19682n)throw Error("replay");
```
Every inequality and forward step is integer. Starting at 649 takes 92 shortcut steps, the largest count in this test. The maximum encountered height is 19682.

## General bounded-overhead exact physical decoder
For any h (even with unknown large cycles) there is an unconditional weaker bound. For h>=2, the first admissible reverse product 2^a v>=16 (10 would output3 and block the next step), middle reverse products >=22 (current value odd >=3 and next value a unit), last >=10. Thus product >=(27/32)(21/22)^(h-2). At h=1 use 9/10. Retain all exponent levels e=g,...,g+K with K=ceil(log2(1/P))-1 where P is any proved positive lower bound for the product (with exact integer comparison 2^(K+1)P>=1). All bigger exponents are dominated. In particular h<=28 needs at most the least exponent and one extra even without any forward-cycle certificate; the above stronger finite receipt makes the extra level unnecessary through225.

Extend the clock to store max carry at each of those finite costs. On ring u->4u+1, let D_u(e) be the best composed carry at total ring cost e, or minus infinity if impossible. Then
 D_u(e)=max(2^e+3 C_prev(u,e), D_{4u+1}(e-2)).
Here C_prev(u,e) is the best actual suffix carry of cost e, omitted if infeasible. Read costs e in increasing order; circular dependency is acyclic in cost because the second branch has e-2. At each u retain only offsets within K above its minimum cost. This is consistent: the next site's minimum satisfies g_ring(u)<=2+g_ring(next), and the suffix minimum is >=g_ring(u), so any needed offset is <=K. Add the forced a0 to ring cost on initial residue as before, with no change to carry. A global uniform K for depths<=H gives an exact bounded-cost envelope in O(H 3^H) work and O(K 3^H) storage, rather than exponentially many reverse-word paths. Since each candidate at target v is an affine function, the physical lower envelope is recovered by comparing these finitely many carries; for h<=225 the original single-cost clock suffices everywhere (with 1,2 special-cased). One may also improve P_h for larger h by certifying more small heights and bounding repeated large values without any assumption on their trajectories.

This is a direct strengthening of the physical-lift step and preserves all earlier stopping opportunities. It does NOT convert finite residue coverage into all-seed descent.
