# Even erasures: exact residue-tree test and the compactness split

The [odd-erasure result](https://github.com/eliottcassidy2000/math/blob/366b5c4904305b41bcf7c46e4ca71d8b0d8de7f9/research/gilbreath-dyadic-newton-swap-erasure-sharp-count-span.md) gives the minimum physical span 2n with n=r(t+1) disjoint adjacent swaps and dyadic dimension r≥2. At **positive even t** the same span is sharp for every r=2,4,8,16. It is not a general even-t formula: for r=32,t=2, the 96-swap bank needs span **at least 197**, not 192. Nevertheless for every fixed dyadic r, the one-gap span 2n is eventually sharp for all t. These are formal integer-generation bounds after erasures, not one-use signed repair guarantees.

## A residue-tree erasure test

Write E_r(x) = (binom(x,j): 0≤j<r). For any r distinct left endpoints, the determinant is the Vandermonde divided by ∏_{j=0}^{r−1} j!. At each depth a in the p-residue tree the numerator contributes Σ_{classes c} binom(n_c,2) to the valuation. This is minimized by spreading r entries as evenly as possible among the p^a classes, and the consecutive chart 0,…,r−1 attains the minimum simultaneously at every depth, with determinant 1. Thus a selection is a unit chart at p **iff every depth has balanced loads**.

At a node of depth a, suppose we need k selected points and let b=floor(r/p^(a+1)). Every child must be able to supply b points; at least k−pb must also be able to supply b+1. To force failure, either kill the b-capacity at one child, or kill the b+1-capacity at p−(k−pb)+1 children. The latter cost is the sum of that many smallest child costs because the children are disjoint. At k=1 kill all points in the node; k=0 is unkillable. This recurrence is exact and avoids enumerating deletions. Minimize over p; primes larger than both r and the endpoint diameter have distinct addresses and need no separate search.

## The one-gap family

Take left addresses x_j=2j+[j≥n/2], j=0,…,n−1. At p=2 each residue mod r appears t+1 times. The residue tree verifies the positive even seed t=2 at r=2,4,8,16, and also t=14 at r=32 and t=10 at r=64. Passing at any t in this family implies passing at t+2: the larger bank consists of an exact translate of the old bank, plus a full length-r block at the outside end of each rail. At odd primes each new block is a unit chart by itself. If neither survives, at least two erasures were spent outside the old bank. At p=2 use the two added copies of each class. The physical lower bound 2n, and the one-gap shape at equality, are as in the odd-erasure proof.

For eventual sharpness, take an odd p<4r, and P the least power of p at least r. The rank test is P-periodic by the characteristic-p binomial identity. A nonzero linear functional on the columns has at least K=ceil(P/r) nonzero residues per cycle: each consecutive length-r block is an integer unit chart, so any length-r interval of residues must contain one. Each residue appears in the two rails together at least n/P−2 times. Thus every nonzero functional has support at least K(n/P−2). Since dyadic r≥2 cannot divide odd P, Kr>P. The bound reaches t+1 as soon as (t+1)(Kr−P)≥2KP, a finite threshold for each such p. For p≥4r, an r−1-set of residue classes can contain at most (r−1)(floor(2n/p)+1)<n−t positions, while any r distinct residues suffice. Thus all primes pass for all sufficiently large t (a crude uniform bound is O(r³)).

## A finite obstruction with five spare sites

For r=32,t=2, a 96-swap bank requires exactly three left endpoints in every class mod 32. Moreover it must have at least three in every class mod 31: a balanced 32-point chart modulo 31 has all 31 classes represented. If one class occurs at most twice erase it. For span ≤196 there are at most five holes between the disjoint adjacent pairs. Writing x_j=2j+h_j with h_0=0 and h_j nondecreasing is exhaustive. With h=1,2,3,4,5 total holes, no sequence meets both residue multiplicities (h=0 fails mod 32). This is a lower bound, not a construction at span 197.

```js
function erase(r,p,A){let K=1;while(K<r)K*=p;const ans=(a,z,k)=>{if(!k)return Infinity;if(z>=K||k===1)return a.length;const b=Math.floor(r/(z*p)),u=k-p*b;if(u<0||u>p)return 0;const C=Array.from({length:p},()=>[]);for(let x of a)C[Math.floor(x/z)%p].push(x);const low=b?Math.min(...C.map(x=>ans(x,z*p,b))):Infinity;if(!u)return low;return Math.min(low,C.map(x=>ans(x,z*p,b+1)).sort((a,b)=>a-b).slice(0,p-u+1).reduce((a,b)=>a+b,0))};return ans(A,1,r)}
function primes(m){const p=[];for(let j=2;j<=m;j++)if(!p.some(q=>j%q===0))p.push(j);return p;}
for(const [r,t] of [[2,2],[4,2],[8,2],[16,2],[32,14],[64,10]]){
 const n=r*(t+1), A=Array.from({length:n},(_,j)=>2*j+(j>=n/2?1:0));
 const min=Math.min(...primes(A.at(-1)).map(p=>erase(r,p,A)));
 if(min!==t+1)throw Error("seed");
}
for(let h=1;h<=5;h++){
 let found=0;const n=96,C=new Uint8Array(32),Q=new Uint8Array(31);
 function go(j,g){
  if(j===n){if(g===h&&Q.every(z=>z>=3))found++;return;}
  for(let u=g;u<=h;u++){
   if(j===0&&u!==0||j===n-1&&u!==h)continue;
   const x=2*j+u, a=x%32, b=x%31;
   if(C[a]===3||Q[b]===6)continue;
   C[a]++;Q[b]++;go(j+1,u);C[a]--;Q[b]--;
  }
 }
 go(0,0);if(found)throw Error("span "+h);
}
```

The mod-31 pruning at count 6 is safe: the other 30 classes each need at least three of the 96 sites. The balanced-chart step packages the [wide-center integral index](https://github.com/eliottcassidy2000/math/blob/0fe12888bb4f39a8ddd1504cced9eee535e16cfc/research/gilbreath-newton-r-plus-one-wide-centers-index-one.md) into named residue-tree choices. Compare also [dyadic repair phases](https://github.com/eliottcassidy2000/abstract-structures/blob/18ed0480624dbff5df5236edf77691a628bcf817/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md) and [uniformizer-depth named arrows](https://github.com/eliottcassidy2000/absolute-shtuka/blob/df79e8e81e058cf6ee21ccfdb6051265559e3dff/sources/project03-dyadic-quadratic-uniformizer-depth-object-arrow-ladder.md): passing one level does not supply the deeper named lifts.
