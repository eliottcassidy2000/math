# A complete exit winner word is one exact interval, not one height

This extends the [prime-panel quotient and survival test](https://github.com/eliottcassidy2000/math/blob/acb8b6944fa6e189c53f21b179f3dd4337ae7d1c/research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md). Keep the ordered list of core drivers d_0,...,d_(r−1) and every strict winner along the actual exit h_(j+1)=|h_j−d_j|, with h_0=b. The all-interior residue is zero modulo M, every d_j is divisible by M, and b is not, so ties cannot occur. An exterior win means h_j>d_j.

## Exact inverse chamber
Start σ_0=1, z_0=0 and set z_(j+1)=z_j+σ_j d_j. For an exterior win retain σ_(j+1)=σ_j; for an interior win negate it. The recorded word holds iff b>0 and at every step
```
σ_(j+1) (b − z_(j+1)) > 0.
```
In that event h_j=σ_j(b−z_j). Proof by substitution into the fold; the displayed inequalities are exactly the branch choices. Thus one pass intersects half-lines, yielding one open interval (L,U), potentially unbounded, or the empty set. A residue r₀ mod M simply picks one arithmetic progression within that interval. The final height is the affine image of that progression, so its exact extrema and cardinality are computable without guessing order, signs or any hidden trajectory. Additional numerical bounds on marked intermediate heights are just extra interval intersections.

Every finite chamber boundary is a multiple of M of size at most S=Σd_j. The number of possible strict winner words is therefore at most min(2^r,S/M+1). The exponential side can occur: take drivers M·(2^(r−1),2^(r−2),...,1); on the first 2^r unit quotient bands the folds expose every word by reflection of successive halves. These are realizable drivers in an integer core: moving inward from the marked endpoint, take the binomial inverse with positive successive differences, so the normalized input heights are 2^(r−1−i)·3^i, i=0,...,r−1. This example does not claim that every such prescribed core occurs on primes.

## Genuine same-word ambiguity
Below 2,000,000, check both exits of maximal same-class cores of length at least five primes, for M=2,3,5,7, through four folds (9,340 tested exits). One matched example at M=2:

* Left exit 16829→16831 into the core 16831,16843,16871,16879,16883 gives b=1.
* Right exit 24671→24677 out of the core 24611,24623,24631,24659,24671 gives b=3.

These have the same observed directed core, the same normalized residue class of the exit (odd), the same four unscaled drivers (6,8,2,6), and the same winner word interior/interior/exterior/interior. The exact chamber is 0<b<6 and the final height is 6−b. Thus the full shared observation allows the three arithmetic heights 5,3,1; two are verified in these actual consecutive-prime examples. The two traces are 1→5→3→1→5 and 3→3→5→3→3. This distinguishes "which branch" from "which lift inside the branch," without assuming that every admissible b is realized by primes.

Above the core cap the monotone survival test is already exact. Below it, this interval is the comparison word's remaining uncertainty, not automatically a singleton. For the two-sided actual core construction, intersect the two chambers and keep the signed difference of their affine endpoints at the first meeting; matched branch words by themselves do not control it.

```js
const X=2000000,Z=new Uint8Array(X+1),P=[];for(let i=2;i<=X;i++)if(!Z[i]){if(i>2)P.push(i);for(let j=i*i;j<=X;j+=i)Z[j]=1;}let total=0,example=null,rep=null;for(const M of [2,3,5,7]){const Q=2*M, seen=new Map();for(let l=0;l<P.length;){let j=l+1;while(j<P.length&&P[j]%Q===P[l]%Q)j++;if(j-l>=5&&l>0&&j<P.length){const C=P.slice(l+1,j).map((v,i)=>(v-P[l+i])/2);for(const side of ["L","R"]){let row=side==="R"?C:C.slice().reverse(), b=(side==="R"?P[j]-P[j-1]:P[l]-P[l-1])/2, h=b, ds=[],z=0,s=1,lo=0,hi=Infinity,W="",track=[h];for(let n=0;n<4;n++){let d=row.at(-1);ds.push(d);z+=s*d;if(h<d){s=-s;W+="I";}else W+="E";if(s===1)lo=Math.max(lo,z);else hi=Math.min(hi,z);h=Math.abs(h-d);track.push(h);if(h!==s*(b-z)||!(lo<b&&b<hi))throw Error('interval');row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));}total++;const k=[M,b%M,...ds,W].join();let old=seen.get(k),v={core:P.slice(l,j),outside:side==="R"?P[j]:P[l-1],side,M,ds,W,track,b,lo,hi:Number.isFinite(hi)?hi:null};if(old&&old.b!==b&&!example&&hi<Infinity)example=[old,v];if(!old)seen.set(k,v);}}l=j;}}console.log({total,example});
```
