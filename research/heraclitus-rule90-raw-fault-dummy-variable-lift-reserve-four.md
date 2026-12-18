# A four-site Gilbreath parity reserve can survive linearly many raw flips

[Littlewood's raw-driver distinction](https://github.com/eliottcassidy2000/math/blob/f09b0d0486f6e500fcfab75405b05f50a16105ae/research/littlewood-gilbreath-source-fault-threshold-and-rule90-pullback.md) identifies the inverse Pascal coefficient count for detecting nonconstant outputs. At larger reserve thresholds the correct object is a distance to sparse Boolean polynomials. It gives an exact lifting rule and concrete robust low-reserve examples.

## Two source distances

On a dyadic block P=2^m, let L be the self-inverse Boolean zeta map. View the vector Lz as the truth table of the Boolean polynomial with coefficients z_i: changing one output bit at i toggles the monomial named by the subset i. For reserve target k≤P/2, a bad output, up to global complementation, has at most k−1 nonzero coefficients. Thus the minimum raw-flip count modulo constants is
```
b_m(z,k) = min over wt(u)<k of wt((Lz + Lu) off address 0).
```
The coefficient vector of a constant output becomes a single raw address at zero, which the complete XOR read cannot distinguish. Let a_m be the same minimum with address zero *included*, using the fixed representative z and bad words with wt(u)<k. Then b_m is either a_m or a_m−1. A raw adversary allowed s flips on the known and bad sides can make their complete output XOR transcripts coincide exactly when b_m≤2s. This statement includes no extra wrong reports.

## Dummy-variable lift, exact

Adjoin e dummy variables to the Boolean polynomial with coefficients z, retaining just the old coefficient subcube (so all new coefficient positions are zero). Its transformed truth table is constant along the dummy-coordinate fibers. Every polynomial with fewer than k monomials still has fewer than k after any restriction of the dummy variables. Therefore on each fiber other than the all-zero one, at least a_m raw positions differ. On the all-zero fiber at least b_m differ once address zero is dropped. The bound is attained by a single old-variable polynomial: an optimizer for b_m also optimizes a_m if b_m=a_m−1, and an optimizer for a_m also optimizes b_m if b_m=a_m. This proves
```
b_(m+e) = (2^e−1) a_m + b_m.
```
The reserve itself does not increase under the lift.

## Exact examples

* **Target two.** The bad tables include zero and the all-ones raw table off zero (the latter is produced by the output singleton at address zero). Thus the minimum distance is at most floor((P−1)/2)=P/2−1 for every z. The two output marks at 0 and 1 attain the bound: the raw polynomial is 1+x₁. Any candidate bad monomial containing x₁ is supported entirely on the opposite half, and any nonconstant monomial not containing x₁ is evenly distributed across both halves. The constant and zero candidates attain at least the same bound. Hence the maximum raw robustness at reserve exactly two is **P/2−1**, for m≥2.
* **Target four, reserve exactly four.** On 16 sites use the four output marks 1,2,4,8. The raw polynomial is x₁+x₂+x₃+x₄. Its full and punctured distances to polynomials with at most three terms are both **6**, verified by the short replay below. The lift to any dyadic P≥16 therefore has distance **3P/8**. It survives all collisions with constant-or-three-mark rivals when each side has at most s raw faults with 2s<3P/8. For P=1440 this formula is not asserted because the transfer here is a dyadic cube. At P=16 the punctured maximum over all outputs is also six, but the larger-block example is a construction, not a claim of global optimality.
* **Maximum ordinary reserve.** At target P/2 every qualifying output is balanced. Flipping the single raw address P−1 toggles only output address P−1 and makes the output unbalanced. Its raw distance is exactly one: no perturbation is insufficient, but that one is enough. Thus the ordinary reserve can be exponentially larger than four while its resistance to source errors is much smaller.

The finite example is a parity carrier in the source fault model, not an assertion of consecutive-prime realization or a Gilbreath wall bound.

```js
const N=16;
const pc=Array.from({length:1<<N},(_,x)=>x.toString(2).replace(/0/g,"").length);
const M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>(j&i)===i?1<<j:0).reduce((a,b)=>a|b,0));
const x=M[1]^M[2]^M[4]^M[8]; let a=N,b=N,checks=0;
const bad=new Set();
function visit(next,left,y){checks++;a=Math.min(a,pc[x^y]);b=Math.min(b,pc[(x^y)>>1]);bad.add(y>>1);
 if(left)for(let i=next;i<N;i++)visit(i+1,left-1,y^M[i]);
}
visit(0,3,0);
if(a!==6||b!==6||checks!==697)throw Error("four-site lift");
for(let x=0;x<1<<(N-1);x++)if(![...bad].some(y=>pc[x^y]<=6))throw Error("finite maximum");
```
