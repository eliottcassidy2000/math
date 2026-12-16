# The ternary shadow guard holds on every row of the long 110 ascent

The [first-spill shadow](https://github.com/eliottcassidy2000/math/blob/3f4fb10f0925cfff048595d5544bd057c329f936/research/collatz-first-spill-sharp-k10-stable-shadow-boundary.md) uses the minus tree rooted at 2. Moving the proposed join earlier requires two **different** trees, rooted at the named phases 7 and 10. It is not enough to pass one wrapped modulus, or to transport the already proved floor at 2.

Let B=8^k m with k≥7, m>0, m≡1 mod 8, n=B−5. At any positive-time point of its first k blocks 110, write the point as D−z with the phase z in {5,7,10} and D the positive shifted height. A fresh inverse path uses a different incoming edge. If it gives a positive source strictly smaller than n, then its number h of odd inverse steps satisfies **h>v₃(D)**. This permits any number of even steps and all m in the family. Combining with the previous k≥10 theorem gives the same relative-to-shadow exclusion at every row of the ascent and at its first spill. Leaving the stable shadow is allowed; this is a necessary condition for a smaller source, not a universal lateral certificate.

## Proof

On the positive shortcut rail, the three successive rows in block j (0≤j<k) have phases 7,10,5 and shifted heights (3/2)(9/8)^j B, (9/4)(9/8)^j B, (9/8)^(j+1) B. An inverse word with h≤v₃(D) from D−z also works integrally from −z, because each prefix divides the difference by at most 3^h and only multiplies by powers of 2. The two inverse branches are 2y and (2y−1)/3. At phase 5 the alternate odd inverse is not integral. At phases 7 and 10 the fresh first step must be even, putting the negative-shadow magnitudes on the 3x−1 shortcut trees whose first hit of {5,7,10} is at 7 or 10 respectively. Thus a fresh path never wraps the three-cycle, and its sites are distinct.

For such a path of length l and h odds, let a=2^l/3^h, and let X be its terminal shadow magnitude. Then the real rival is aD−X. The shell argument in the [first-spill proof](https://github.com/eliottcassidy2000/math/blob/77dad32d691e66a818e6d7525495814d71ea5269/research/collatz-first-spill-stable-ternary-shadow-all-length-exclusion.md) applies to first-hit paths as well: in each shell at most j sites can meet the cycle before j forward steps, and on the rest the j-step map is injective along the path. The minus carry is nonpositive. Additionally X_i≥5 throughout because 1,2,3,4 lead to 1. Thus the j=1,2 shell terms are empty, removing 1+5/4 from the previous upper bound 14. In particular
$
X/a=z\prod_{\text{odd inverse steps from }x}(1+1/(2x))<z e^{12}.
$
The sharp floors are a≥32/27 at 7, attained by the five-step shadow from 9, and a≥2 at 10, attained by 20 in one step. To prove them at **every length**, any counterexample would have endpoint below 20e^12<2^22; classify each endpoint in this finite range by its first hit using the exact replay below. Visiting a cycle disjoint from {5,7,10} is a conclusive negative. The code compares powers as integers, not floating slopes.

Now at phase 7, D−B/a≥(3/2−27/32)B=(21/32)B. At phase 10, D−B/a≥(9/4−1/2)B=(7/4)B. Both margins strictly exceed z e^12 for B≥2^21 (use e<11/4 and (11/4)^12<196608). Hence aD−X>B>n in both cases. These are three named comparisons to one starting seed, not a comparison of the three modular page numbers.

For example the −7 optimum is the magnitude path 9→13→19→28→14→7 on 3x−1. Its forward 11100 gives the actual alternate source (16/9)B−9 at the first positive phase-7 row, larger than n. The old prime-square endpoint-release analogy (8 and 9 both need another edge) is literal here only as a warning about boundary motion: replacing the spill by an earlier boundary changes the tree and the coefficient floor but still cannot remove the ternary guard. The named mark is the pair (phase, shifted height), with v₃(D)=2j+1+v₃(m) at 7 and 2j+2+v₃(m) at 10.

## Exact replay (Node.js)

```js
const U=2**22, st=new Uint8Array(U+1),len=new Uint16Array(U+1),
  od=new Uint16Array(U+1),big=new Map();
for(const x of [1,5,7,10])st[x]=x;
const J=[],S=[];
for(let j=0;j<=1200;j++){J.push(2n**BigInt(j));S.push(3n**BigInt(j));}
const mins={7:[5,3],10:[1,0]}, counts={7:0,10:0};
function get(x){return x<=U?(st[x]?[st[x],len[x],od[x]]:null):big.get(x)}
function put(x,t,j,s){
  if(t===1){j=0;s=0}
  if(j>=J.length||s>=S.length)throw Error("power table too short");
  if(x<=U){st[x]=t;len[x]=j;od[x]=s;}else big.set(x,[t,j,s]);
}
for(let n=1;n<=U;n++){
 if(st[n])continue;
 let x=n,path=[], seen=new Set(),e;
 while(!(e=get(x))){
   if(seen.has(x)){e=[1,0,0];break}
   seen.add(x);path.push(x);
   if(!Number.isSafeInteger(3*x-1))throw Error("unsafe integer");
   x=x%2?(3*x-1)/2:x/2;
 }
 let [t,j,s]=e;
 for(let i=path.length-1;i>=0;i--){
   const X=path[i];j++;s+=X%2;put(X,t,j,s);
   if(t===7||t===10){const [p,q]=mins[t];
     if(J[j]*S[q]<J[p]*S[s])throw Error("below claimed floor: "+X);}
 }
}
for(let i=1;i<=U;i++)if(st[i]===7||st[i]===10)counts[st[i]]++;
if(counts[7]!==1122824||counts[10]!==236304)throw Error("first-hit census");
if(11n**12n>=196608n*4n**12n)throw Error("rational height guard");
```
