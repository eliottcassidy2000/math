# A bounded-input terminal collar on the actual prime-2 wall

**Exact sufficient criterion; finite prime census.** The two global tasks in the [previous terminal reset reduction](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) can be replaced by a shorter stopping rule. There is no need to show every suffix inequality, or separately estimate the next prime against the full driver sum. The new rule retains an integer entrance bound, not the early comparison history or the residue of the entrance.

Let the genuine fixed prefix end at prime p_(d−1), with right edge c_0=p_(d−1), even c_1,…,c_(d−2), and c_(d−1)=1. Let the next gap be g=p_d−p_(d−1). From t_1=g the right edge of the append satisfies t_(i+1)=|t_i−c_i|. If an even bound B dominates g and every driver before a chosen terminal collar, then the unknown incoming height of that collar lies in {0,2,…,B}: an absolute difference never exceeds the larger input. Two concrete valid choices are the largest genuine prime gap through p_d, and max(g,c_1,…,c_(d−2)). In the first choice, each off-wall driver is a descendant of genuine gaps between odd primes, hence no larger than the record gap.

Start the collar at the last unit driver and initialize U=2, since both 0 and 2 map to 1. While U<B, inspect the next driver c going backward. If c≤U, replace U by U+c. If c>U, this sufficient test cannot continue by retaining a full interval; this is not an assertion of a failed prime wall. Once U≥B, stop: every even incoming height bounded by B produces apex 1, independently of all pre-collar comparison directions. The point is that the full inverse image of {0,2,…,U} on the nonnegative even lattice is exactly {0,2,…,U+c} when 0≤c≤U. The cap can be chosen at each cut as max(g, the drivers strictly before that cut), since only that prefix must preserve the input bound.

The freshly accepted collar is the **shortest terminal suffix safe for every even input ≤B** for this fixed cap. For every shorter suffix along the complete expansion, its maximal safe entrance is its current U<B; on input U+2 every step subtracts, and the final height is 3. Thus the sharpness is for a bound-only certificate, not for the actual single incoming height after the prefix. In particular using g as B without bounding the earlier drivers is invalid: e.g. an earlier driver 6 can turn input 2 into 4.

## Exact census

For 22,042 appends, from p_2=5 through p_22043=249,989, neither of the two fixed-cap tests failed. With the global record-gap cap the maximum shortest collar is **128 drivers** (including the last unit), attained only at p_16423=181,141, with B=86. With the exact edge-maximum cap the maximum is **93 drivers**, attained only at p_16880=186,569, with B=70. These are maxima over the enumerated appends, not universal depth bounds. The latter formula needs only a scalar summary of the earlier drivers; it does not claim one can compute the collar without computing the actual differences.

The [staircase address/survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) explains why the cut must retain a height state. The [dyadic delay example](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) warns that the number of inspected drivers does not follow from bounded heights alone. Likewise [fragmented entrances for supplied gaps](https://github.com/eliottcassidy2000/math/blob/7e1011998b181fd6e525dcac1e6cb2f6927fa073/research/gilbreath-integer-first-exit-transfer-fragmented-entrances.md) prevent blindly replacing all live entrances by an interval. Here completeness is verified step by step, and the question is a single anchored apex rather than the exit address across multiple appends.

**Open obligation:** show that along the actual prime tape the reverse interval reaches an available entrance bound before the first oversized driver, or handle the exceptional entries by another argument. The census does not establish this at arbitrary prime heights.

## Exact replay (Node.js or equivalent V8)

```js
const N=250000,C=new Uint8Array(N),P=[];
for(let i=2;i<N;i++)if(!C[i]){P.push(i);for(let j=i*i;j<N;j+=i)C[j]=1}
const R=new Int32Array(P.length); R[0]=2;
let B=0,edge=0;const stats=[{top:0,at:[],fail:0},{top:0,at:[],fail:0}];
for(let d=1;d<P.length;d++){
 if(d>=2){
   const g=P[d]-P[d-1]; B=Math.max(B,g);
   let U=2,L=1;
   if(R[d-1]!==1) throw Error("previous wall");
   const caps=[B,Math.max(g,edge)];
   for(let k=0;k<2;k++){
     let U=2,L=1;
     while(U<caps[k]&&L<d-1){
       const c=R[d-1-L];if(c>U)break;
       U+=c;L++;
     }
     const z=stats[k];if(U<caps[k])z.fail++;
     if(L>z.top){z.top=L;z.at=[[d,P[d],caps[k],U]]}else if(L===z.top)z.at.push([d,P[d],caps[k],U]);
   }
 }
 let t=P[d]; edge=0;
 for(let i=0;i<=d;i++){const c=R[i];R[i]=t;if(i>0&&i<d&&t>edge)edge=t;t=Math.abs(t-c)}
}
if(P.length!==22044||P.at(-1)!==249989||stats[0].top!==128||stats[1].top!==93||stats.some(v=>v.fail||v.at.length!==1)||stats[0].at[0][1]!==181141||stats[1].at[0][1]!==186569) throw Error("census mismatch");
console.log(stats);
```
