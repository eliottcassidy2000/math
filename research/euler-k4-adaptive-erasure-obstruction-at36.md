# K4: 36 erasures obstruct the information-optimal read budget

Complement the [uniform reserve proving 6+s through 23 erasures](https://github.com/eliottcassidy2000/math/blob/37eb468b97a2399851c506870461e0927a7815c2/research/chan-pak-k4-h-index-adaptive-erasure-reserve-23.md) for the original 193 physical masks. **At 36 erasures, 42 total attempts are impossible.** This upper bound on the range of optimality counts what an adversary can erase over successive fibres, rather than requiring one uniform reserve. The exact last optimal erasure allowance is now between 23 and 35.

## Adversarial recursion that relaxes previous erasures

If S has size 2^k, preserving a budget of k successful bits forces every nonerased probe to bisect S. Otherwise the adversary selects the larger child and then spends any remaining erasures before the next successful answer. At each fibre we may even **restore every previously erased mask for free**; failure in this easier game is a valid lower bound on physical attempts. Erasures at the same fibre still cannot be reread before a successful branch.

Define D(S) as the least erasure budget that suffices to foil k successes in this relaxed game; take a large sentinel at singleton fibres. For each physical balanced mask, its score is the lesser D of its two children. If there are B such masks with scores z_0≥…≥z_(B−1), then
    D(S)=min(B, min_{0≤i<B}(i+z_i)).
For the upper (adversarial) direction, with total e=i+z_i, erase any chosen masks scoring strictly above z_i; there are at most i of them. If the solver chooses anything else, use the weaker child and at least z_i remaining erasures. Alternatively erase all B balanced masks; any unbalanced success is insufficient. Conversely for e<D(S), after j erasures with j≤e, scores at positions ≤j are >e−j (or there would be j+z_j≤e). At least one of those j+1 masks remains, and either child is then solvable in the relaxed game. Restoring past erasures at a child makes this converse a statement about the relaxed game only.

For the original bank there are 65 balanced physical masks at the root. The best child score is 36; the next three are 35, and all others at most 34. The full recursion yields D(root)=36. Thus even after restoring erased masks whenever the candidate fibre shrinks, the solver cannot guarantee recovery from 42 attempts with up to 36 erasures. This does not exclude optimality at 35.

## Replay

Use A from the [original six-read note](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) in the same 193-physical-mask model; do not merge equal truth columns.

```js
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pc(x){return pc32(Number(x&0xffffffffn))+pc32(Number(x>>32n))}
const bank=[...A.values()], full=(1n<<64n)-1n,memo=new Map();let root;
function defeat(S,k){
 if(!k)return 194;
 if(memo.has(S))return memo.get(S);
 const scores=[];
 for(const q of bank){
  const V=S&q;if(pc(V)!==(1<<(k-1)))continue;
  scores.push(Math.min(defeat(V,k-1),defeat(S^V,k-1)));
 }
 scores.sort((a,b)=>b-a);
 let m=scores.length;for(let j=0;j<scores.length;j++)m=Math.min(m,j+scores[j]);
 if(k===6)root=scores;
 memo.set(S,m);return m;
}
if(defeat(full,6)!==36||root.length!==65||root.slice(0,5).join()!=="36,35,35,35,34")throw Error("adversary");
```
