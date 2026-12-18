# A cubic rescaling patch reduces the discarded-block ladder to logarithmically many holes

[Hadamard kept the first discarded octahedral translate](https://github.com/eliottcassidy2000/math/commit/969e7d1db2c00f356e8428e342ee67a4d4afddfc), leaving a small gap next to the main block and a copy of the preceding hole. [Weil repaired that copy recursively](https://github.com/eliottcassidy2000/math/commit/c866057b0579c7b24a0155f41f47c9f7a6773f23), giving O(X^(1/3)) misses. **A second, two-index patch fills the small gap too.** From some stage onward, every leftover set is a translate of the same finite defect. The cumulative missing count is **O(log log X)** without increasing the slot count or the order of the index cost. This is a growing-slot construction, not a fixed-slot or all-target theorem.

Write O(x)=(2x³+x)/3 and q(x)=O(x+1)−O(x). Use the marked ladder's notation I_j=[C_j,B_j] of length L_j and cap H_j. Put H=H_j, h=H_(j−1), g=H_(j−2), and δ=q(H)−L_(j−1). The short gap just after B_j has δ integers. Keep the following additional translate, using exactly the stage-j number of slots:

    K_j = I_(j−2) + O(2h) + O(H−7).

The two new indices both exceed g and are distinct for all sufficiently large j, since H/h→∞; both are ≤H+1. Its right endpoint is B_j + Δ, where, writing G_(j−2)=O(g+1)−L_(j−2),

    Δ = O(2h)+O(H−7)−O(h)−O(H)
      = 7(G_(j−2)−δ) + 112H−224−2h.

The first identity keeps the original three endpoints B_(j−2), B_(j−1), B_j registered. For the second, use O(2h)−8O(h)=−2h, L_(j−1)=O(h)−G_(j−2), and sum q(H−i) for i=1,…,7. Since 1≤δ≤4H and G_(j−2)>0, eventually Δ≥δ. In the opposite direction Δ=O(H+G_(j−2))=O(h^(3/2)), whereas L_(j−2)≈2h². Consequently Δ≤L_(j−2), so the translate starts at or before B_j+1 and ends at or after B_j+δ. It fills all of the left defect. For the published illustrative seed its sixth-rung patch covers all 1,344,769 previously missing left values, with Δ=56,505,242 inside a patch of length 180,533,915.

On the right, use Weil’s exact translate of the previously repaired hole by O(H+1). Its earlier cap is at most h+1, hence appending H+1 creates no repeated index. Clip the new patch to the small gap and carry the old residual set forward only on that right portion. From any sufficiently large starting rung the remaining gap cardinality is now constant, not a sum of increasingly big terms. Because log H_j grows geometrically, there are only O(log log X) rungs before X. The new total index is O(H): the old interval or repair contributes at its earlier scale, and the new indices cost O(H). This proves the result on any actual certified seed with the ladder hypotheses. Clipping deliberately preserves the finite residual; other representations may hit it.

## Why the 7 arises, and the same patch for all five cubics

After centering a rational polynomial cubic, write F(x)=A x³ + B x + C, A>0 on x∈ρ+Z; physical indices differ from x by ρ. Use an integer d≥2 with (d−1)ρ∈Z and let s=d³−1. The replacements 2h,H−7 are now d h,H−s, both on the same affine lattice. The exact endpoint shift is

    Δ = s(G_(j−2)−δ) + 3AH s(s+1) − A s(s+1)(s−1)
        + B(d−d³)h − C s.

Here q(x)=F(x+1)−F(x) and 0<δ≤6AH. This follows by summing q(H−i)=q(H)−6AHi+3Ai(i−1) and using F(dh)−d³F(h)=B(d−d³)h−Cs. For large rungs the lower bound on Δ−δ is 3A(s+1)(s−2)H+O(h+1)>0, while the upper bound is still O(h^(3/2))≪L_(j−2). The same slot-preserving patch works for any such cubic with an actual seed, positive growing caps, and a positive initial gap. The five Pollock families all admit rational centering; no common seed is assumed.

Three archived mechanisms: [Berggren re-addressing](https://github.com/eliottcassidy2000/math/commit/7753cddad9fa191984abba0e8a6b83b7666cc0c1) suggests replacing an address rather than adding a variable; [toothpick caps](https://github.com/eliottcassidy2000/math/commit/1012d303da922e928782ea34cf999cf312f9862c) motivate storing the previous cap as part of the state; [the Vitali overlap selector](https://github.com/eliottcassidy2000/math/commit/0d00dcfe8a470950526bbd80c3f4fd8693260960) separates filling the left overlap from transporting the marked right residual.

## Exact replay for the illustrative seed

```js
const O=n=>(2n*n*n*n+n)/3n,q=n=>2n*n*n+2n*n+1n;
function cap(L){let l=0n,r=1n;while(q(r)<=L)r*=2n;while(r-l>1n){const t=(r+l)/2n;if(q(t)<=L)l=t;else r=t;}return l+1n;}
let C=[41n],L=[444n],H=[8n],rows=[];
for(let j=1;j<=12;j++){
 const h=cap(L[j-1]);H.push(h);C.push(C[j-1]+O(H[j-1]+1n));L.push(L[j-1]+O(h)-O(H[j-1]+1n));
 if(j<6)continue;
 const z=H[j],b=H[j-1],old=H[j-2],G=O(old+1n)-L[j-2],delta=q(z)-L[j-1];
 const k=2n*b,l=z-7n; if(k===l||l<=old||k<=old||k>z+1n)throw Error('cap');
 const Delta=O(k)+O(l)-O(b)-O(z);
 if(Delta!==7n*(G-delta)+112n*z-224n-2n*b)throw Error("identity");
 if(Delta<delta||Delta>L[j-2])throw Error("overlap");
 rows.push([j,z.toString(),delta.toString(),Delta.toString(),L[j-2].toString()]);
 if(j===6&&rows[0].join()!=='6,534679,1344769,56505242,180533915')throw Error('first example');
}
console.log(rows.slice(0,5));
```
