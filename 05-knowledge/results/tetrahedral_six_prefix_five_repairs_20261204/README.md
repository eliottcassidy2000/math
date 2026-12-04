# Six tetrahedra: a longer certified interval, and exact five-term repairs

The universal six-term assertion is **not proved** here. The unconditional all-target theorem I could verify is [Watson's eight-term bound](https://doi.org/10.1112/jlms/s1-27.2.217); the [modern decomposition paper](https://scholar.nycu.edu.tw/en/publications/efficient-algorithms-for-decomposing-integers-as-sums-of-few-tetr/) likewise distinguishes eight from the open five-term conjecture. These statements concern positive terms, with zero omitted. The results below give a finite six-term theorem, unbounded explicit six-term families, and exact five-term tests for two construction routes. There is no known integer requiring six reported here.

## 1. A verified six-term prefix using the previous four- and five-term certificates

Write T(a)=a(a+1)(a+2)/6. Use the repo's [five-term Ferrers prefix](../pollock_ferrers_local_moves_20261203/SHELLS.md) through L=61059882188714091 and its [four-term interval](../pollock_dual_solids_eight_bridge_20261203/README.md) [C,U]=[343868,256000000000]. This section inherits these two certificates; it does not rerun their large computations.

Every interval [T(a),T(a)+L] is six-term. The gap from T(a-1) to T(a) is a(a+1)/2, so the largest contiguous anchor reached using these intervals alone is a=349456383, giving the inclusive endpoint 7112588603330669210543211. An additional exact overlap computation bridges the next **10,000** nominal gaps using intervals
```
[T(a)+T(b)+C, T(a)+T(b)+U].
```
These have two anchor terms and four residual slots, never seven terms. For the gap just after T(j)+L scan a=j-d, 0≤d≤250. At the first still-uncovered integer x, for each a use the largest b with T(a)+T(b)+C≤x. No smaller b for that a has a farther right endpoint. Advance to one past the farthest certified endpoint, or record a gap if no candidate reaches x. This is a literal interval analogue of [settling the next candidate](https://arxiv.org/abs/2612.03886). In the certificate each nominal gap needs at most 16 auxiliary windows. Final inclusive six-term endpoint:
```
7113199219625246854488211
```
Only integer comparisons settle coverage. Cube-root estimates in the code just initialize an index that is then corrected exactly.

## 2. Which certified six-term cases still need a different five-term argument?

In a certified six-term representation N=T(a)+r, retaining T(a) in a five-term representation works iff r is a sum of at most four tetrahedra. Through U the only misses are the 241 known residuals, largest 343867; for r>U this four-term certificate says nothing. For the two-anchor windows in §1, retaining both anchors while saving a slot instead asks for a three-term residual, not a four-term one. Failure of an anchor test is not failure of the five-term conjecture.

An explicit repair illustrates the distinction. At a=10000, the six-term representation T(10000)+10+4+1+1+1 cannot be shortened **while retaining T(10000)**, because 17 is not a sum of four tetrahedra (only 1,4,10 are available). Lower the anchor by one. The exact new residual is 50005017, and
```
T(10000)+17 = T(9999)+T(1)+T(288)+T(496)+T(534).
```
In general this one-index repair for a hole e works whenever a(a+1)/2+e lies in the certified interval [C,U]. For larger heights the lower anchor still provides a well-posed residual target, but its representation needs a new argument.

## 3. An infinite six-term chart, with a sharp five-term boundary inside it

Use Θ(u)=(u³−u)/6=T(u−1) for u≥1, and Δ(j)=j(j+1)/2. Fix m≥6, s=2m+1, and pair indices (m−j,m+1+j). They contribute
```
B_s + s Δ(j),   B_s = (s³−s)/24.
```
For every integer 0≤R<Δ(m), Gauss's three-triangular theorem gives a representation of N=3B_s+sR in six slots by three such pairs: automatically every j≤m−1, so every centered index is at least one. If R<Δ(m−1), every row in this chart is positive. A row can exit exactly when one offset reaches m−1, leaving centered index 1, of value zero.

At the first exit band write R=Δ(m−1)+D with 0≤D<m. Then N=(2m+1)(m²+D). Within this chart five positive terms suffice iff D is a sum of two triangular numbers, equivalently **4D+1 is a sum of two squares**. Necessity follows by peeling off the boundary pair. For sufficiency put its offset at m−1 and use the two remaining triangular offsets; since D<m, neither of them reaches the boundary. The familiar two-square transformation is (j+k+1)²+(j−k)²; conversely an odd sum of two squares allows nonnegative triangular indices by the same change of variables, ordering the absolute square roots first. The resulting five-term identity can be viewed as keeping the other two pairs and replacing the exiting pair by the single row Θ(2m).

D=5 gives 4D+1=21, so (2m+1)(m²+5) always has a six-term certificate and always fails this **particular** five-term chart. It is not an absolute counterexample: at m=6, 533=Θ(14)+2Θ(2)+Θ(5)+Θ(7), using a different set of indices. Other tested repairs include 2011005=Θ(229)+Θ(3)+Θ(22)+Θ(36). Merely shifting the common odd pair sum a fixed number of places does not repair D=5 at all large m: if s'=s+2h divides N, then it divides the fixed integer −2h((2h+1)²+20), obtained by reducing 4N=s((s−1)²+20) modulo s'. For fixed h≠0 this eventually fails.

## 4. A concrete limit on a global six-term proof by equal centers

For three pairs of the same odd index sum s, the total is a multiple of s. For even index sum 2a, the formula is N=6Θ(a)+a(x²+y²+z²), a multiple of a. In either case the divisor is comparable to N^(1/3), since at least one member of each pair is at least half its index sum and all members are at most that sum. Large primes are therefore absent from this whole equal-center scheme, regardless of how aggressively the center is chosen. In fact this scheme covers a density-zero set: on [X,2X] its divisor lies in a fixed-factor interval at scale X^(1/3), and a bounded number of dyadic applications of [Ford's divisor-in-an-interval estimates](https://arxiv.org/abs/math/0607473) gives o(X) candidates.

Unequal pair sums avoid this particular obstruction, and there is a concrete first step: use odd sums p,p+4,p+6 for a prime p>3. Modulo p their variable parts have coefficients 0,4,6 multiplying triangular offsets. For each of the latter two pairs the entire triangular residue set of size (p+1)/2 is realized with both centered indices at least two: take offsets j=0 through (p−1)/2. Two subsets of F_p of size greater than p/2 sum to the entire field. Thus the common-divisor barrier disappears at the scale prime, with positivity preserved for those two pairs. This is not yet a global solvability theorem. The remaining normalized residual at the first pair must hit an actual triangular number and fit its size interval; merely making it integral does not suffice.

## Replay for the interval extension

```js

const T=a=>a*(a+1n)*(a+2n)/6n,L=61059882188714091n,U=256000000000n,C=343868n,A=349456383n;
function floorT(n){let a=BigInt(Math.floor(Math.cbrt(Number(n)*6)));while(T(a)>n)a--;while(T(a+1n)<=n)a++;return a;}
function cover(j,maxD){let lo=T(j)+L+1n,hi=T(j+1n)-1n,cur=lo,cert=[];
 while(cur<=hi){let best=cur-1n,arg=null;
 for(let d=0;d<=maxD;d++){let a=j-BigInt(d),m=T(a);let b=floorT(cur-m-C);if(b<0n)continue;let u=m+T(b)+U;
 if(u>best){best=u;arg=[String(a),String(b),String(cur),String(u)];if(best>=hi)break;}}
 if(best<cur)return {j:String(j),width:String(hi-lo+1n),gap:String(cur),done:false,cert};
 cert.push(arg);cur=best+1n;}
 return {j:String(j),width:String(hi-lo+1n),done:true,cert};
}

let j=A, maxBridge=0; for(;j<A+10000n;j++){
 const z=cover(j,250);if(!z.done)throw Error(JSON.stringify(z));
 maxBridge=Math.max(maxBridge,z.cert.length);
}
if(T(j)+L!==7113199219625246854488211n)throw Error("endpoint");
console.log({lastIndex:String(j),endpoint:String(T(j)+L),maxBridge});

```
