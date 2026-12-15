# The maximum Gilbreath height has an exact binary-hull survival law

Extends [the sparse-height experiment](https://github.com/eliottcassidy2000/each-problem/blob/6b73b1162c5af0eb85d09cc9dd16970f5b46b105/gilbreath/sparse-height-exceptions-penultimate-rail-screen.md) with a deterministic test for the **top** height at every cap, not just cap two.

**Theorem.** Suppose the initial row has all heights in [0,H], with integer H>0. A depth-d cell is H exactly if (i) every leaf in its entire length-d+1 hull belongs to {0,H}, and (ii) the XOR on its Lucas submask leaves of the indicator of H is one. Condition (i) applies even to leaves at which the Pascal coefficient is even.

**Proof.** The cap cannot rise. A gate can reach H only from H and 0. By induction the H parent's entire hull is binary in units of H. The other parent's hull shares all but one of those leaves. Its exterior leaf is therefore the only one that might not be divisible by H. Each absolute fold preserves divisibility wherever it compares multiples of H; on the unique boundary chain affected by the exterior leaf the residue at each step is that of the leaf up to sign. The other parent's zero height forces this residue to vanish. Its exterior leaf is in [0,H], so is 0 or H. This proves the necessary hull condition, including the d=1 base case. On such a hull the full dynamics is XOR in units of H, giving necessity and sufficiency of (ii) by Lucas. This works on a periodic lift as well, even for overlapping physical indices.

## Consequences

- The longest run of extreme leaves (0 or H) is an a priori cap on lifespan: if that run has finite length L, no H can remain at depth L. It is sharp: a run with a single H on its edge has H at depth L−1. A bit at an interior blocked leaf is not an adequate substitute for the entire run test.
- In a periodic tape of period n with at least one intermediate value, the maximum drops by depth n−1. Starting at height cap H, this gives at most (H−1)(n−1) folds before entering some alphabet {0,c} (including the all-zero case). Stop at the *first* such row; the scaled binary alphabet is invariant, though its nonzero heights can later vanish. Period (H,0,...,0,1) shows the one-drop bound n−1 is sharp for H≥2.
- To find the first row without H, binary search on depth: if a later H exists, some H was present one row earlier. At any one depth, a sliding count of intermediate leaves tests the hulls in O(n) and at most popcount(d) packed/XOR sweeps compute the Lucas read. This gives O(n log² n) ordinary operations for a finite length-n row, without tracing the heights below H. If the last nonempty row still has H, return the empty-row sentinel.

The [binary drop criterion](https://github.com/eliottcassidy2000/math/blob/027cce3e1182233984ef4fb47010847f5f221457/research/gilbreath_penultimate_rail_actual_half_gap_pascal_veto.md) contributes the XOR on the surviving alphabet, the [prime-label displacement](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md) motivates using divisibility on the single unshared limb, and the [joint-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) supplies the distinction between preserving a layer and recovering lower heights.

## Actual odd-prime half-gaps and replay

On the first 262,144 gaps after 3 (endpoint 3,681,151), the first row with cap 2 is depth 110. The longest zero-or-two run in that row has length 18, but the Lucas test kills every remaining 2 after just two more folds. A 2 still survives at depth 111 at zero-based index 141,706. Thus this certifies 112 from the cap-two row without replaying the final two full rows. The outcome does not prove a uniform cutoff for the infinite prime array, since neither the depth-110 cap nor its run lengths were certified beyond the sample.

The second run checks 19,871,876 cell/cap tests exhaustively for finite rows of lengths 2–8 and caps 2–4.

<details><summary>JavaScript</summary>

```js
console.log((()=>{
const P=3681151,S=new Uint8Array(P+1);for(let p=2;p*p<=P;p++)if(!S[p])for(let i=p*p;i<=P;i+=p)S[i]=1;
const x=[];let last=3;for(let p=5;p<=P;p+=2)if(!S[p]){x.push((p-last)/2);last=p;}
let a=Uint16Array.from(x),len=a.length,t=0;const tail=[];for(;;){let max=0;for(let j=0;j<len;j++)if(a[j]>max)max=a[j];tail.push(max);if(max<=2)break;for(let j=0;j+1<len;j++)a[j]=Math.abs(a[j]-a[j+1]);len--;t++;}
let runs=[],j=0;while(j<len){if(a[j]&1){j++;continue;}let i=j;while(j<len&&!(a[j]&1))j++;runs.push([i,j]);}
let maxLen=Math.max(...runs.map(([i,j])=>j-i)), lastTall=-1, witness;
for(const [i,j] of runs)for(let d=Math.max(0,lastTall+1);d<j-i;d++)for(let s=i;s+d<j;s++){let v=0;for(let q=d;;q=(q-1)&d){v^=a[s+q]/2;if(!q)break;}if(v){lastTall=d;witness={s,d,word:Array.from(a.slice(s,s+d+1))};break;}}
return {n:x.length,t,lastTall,firstBinary:t+lastTall+1,maxLen,tail:tail.slice(-6),witness:witness?{s:witness.s,d:witness.d}:null,runs:runs.length};
})());
console.log((()=>{
let checked=0;
for(let n=2;n<=8;n++)for(let h=2;h<=4;h++){
 for(let index=0;index<(h+1)**n;index++){
  let q=index,A=[];for(let i=0;i<n;i++){A.push(q%(h+1));q=Math.floor(q/(h+1));}
  let a=A;
  for(let d=0;d<n;d++){
   for(let i=0;i<a.length;i++){
    let allowed=true;for(let j=i;j<=i+d;j++)if(A[j]!==0&&A[j]!==h){allowed=false;break;}
    let p=0;if(allowed)for(let j=d;;j=(j-1)&d){p^=+(A[i+j]===h);if(!j)break;}
    if((a[i]===h)!==(allowed&&!!p))throw Error("mismatch");checked++;
   }
   a=a.slice(1).map((v,i)=>Math.abs(a[i]-v));
  }
 }
}return checked;
})());
```
</details>
