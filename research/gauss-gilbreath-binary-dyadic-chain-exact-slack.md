# Exact worst-case slack of the dyadic Gilbreath lift bound

[Cauchy's residue-chain estimate](https://github.com/eliottcassidy2000/math/blob/9e5e62022ffe2a6b2cadd67937061cd61edb5202/research/cauchy-gilbreath-pascal-lift-residue-chain-mass.md) minimizes each dyadic chain independently. Its relaxed answer can be strictly below the true minimum. The **largest possible underestimate can be computed without searching old words**, and has a closed form on equal-length chains.

Let the old binary word x have length n, let j≥1, let q be the least power of two at least j, and put k=q−j, N=n+j. Assume n≥k, so all q chains are present. Write R(x) for the dyadic comparison relaxation and E(x) for the exact minimum weight of a binary lift solving Δ^j y=x. If N=Lq, then
~~~
max_x (E(x)−R(x)) = 0                         when k=0,
max_x (E(x)−R(x)) = L · 2^floor(log₂ k)       when k>0.
~~~
In fact a worst case always has Δ^k x=0, even at unequal chain lengths. The unequal-chain maximum is the weighted radius described below, not a claim about any fixed observed prime edge.

## Why zero comparisons are extremal

Set c=Δ^k x. Once c is fixed, the relaxed lifts have independently complementary choices on the q residue chains. Choose a lighter representative on each chain (arbitrarily break ties). Switching chain i costs δ_i, the absolute difference between the two possible masses. This cost is between zero and the full chain length ℓ_i. The true lift condition imposes a coset of a fixed binary subspace on the chain switches: the residual Δ^j y−x lies in ker(Δ^k), so its first k entries determine it.

Represent a switch vector on the q residues as v(z). A change preserves Δ^j y exactly iff (1+z)^k divides v in F₂[z]: cyclic adjacent XOR is multiplication by 1+z up to multiplication by an invertible shift, and z^q−1=(1+z)^q. Checking the finite old word is sufficient because its first k residual bits determine the periodic residual. Therefore E(x)−R(x) is the least switch cost for one specified congruence class mod (1+z)^k. It cannot exceed the largest congruence-class minimum with weights ℓ_i in place of δ_i.

This bound is attained: take c=0, when each chain is constant and the lighter representative is all-zero, so δ_i=ℓ_i. Every residue class can arise by taking x to be Δ^j of its corresponding constant-on-chains lift. Thus the **exact worst deficit** is the largest of these weighted congruence-class minima. One can compute it by a weighted syndrome recurrence on k bits; no enumeration of the original n-bit tape is needed.

## Exact equal-weight radius

Only the residue of the position modulo r matters, where r is the least power of two at least k: z^r=1 mod (1+z)^k. Repeated generators can be merged by retaining their cheapest representative. For equal chain length L it remains to compute the covering radius of the ideal (1+z)^k on r binary positions, multiplied by L.

If k=r, that ideal contains only zero in the r-coordinate quotient, so the radius is r. Otherwise r=2s with s<k<2s. Write v=a+z^s b=(a+b)+(1+z)^s b, with a,b of degree less than s. A residue class fixes u=a+b exactly and fixes b modulo (1+z)^(k−s). Complementing b preserves the latter class, since the all-ones polynomial is (1+z)^(s−1), and then also complements a. The two candidate weights sum to 2s, so the minimum is at most s. Choose u all ones: each pair of coordinates then contributes exactly one, forcing s. This gives the formula. For unequal chain lengths the worst deficit lies between floor(N/q) times this radius and ceil(N/q) times it.

For instance with three layers and 16 fine sites the underestimate can be 4 (old word all ones), with five layers it can also be 4, and with nine layers it can again be 4. An alternating old word can instead be exact even at three layers, as Cauchy found. This separates mass cancellation inside the chains from the small missing comparison between their phases. It is a binary-lift calculation after entry, not a proof of prime renewal.

## Exact small replay

```js
const bit=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
const dif=(m,k,n)=>{for(let i=0;i<k;i++)m^=m>>>1;return m&((1<<n)-1);};
function census(j,N){let q=1;while(q<j)q*=2;const k=q-j,n=N-j,nc=N-q;
 const minimum=new Int8Array(1<<n).fill(100), relaxed=new Int8Array(1<<nc).fill(100);
 for(let b=0;b<1<<N;b++){const wt=bit(b),x=dif(b,j,n),c=dif(b,q,nc);minimum[x]=Math.min(minimum[x],wt);relaxed[c]=Math.min(relaxed[c],wt);}
 let gap=0,zero=0;for(let x=0;x<minimum.length;x++){const c=dif(x,k,nc);gap=Math.max(gap,minimum[x]-relaxed[c]);if(!c)zero=Math.max(zero,minimum[x]);}
 if(gap!==zero)throw Error("zero comparison is not extremal");
 const h=k?2**Math.floor(Math.log2(k)):0;
 if(N%q===0&&gap!==(N/q)*h)throw Error("sharp formula");
 return gap;
}
for(let j=1;j<=16;j++){let q=1;while(q<j)q*=2;for(let N=q;N<=16;N++)census(j,N);}
console.log(census(3,16),census(5,16),census(9,16),census(13,16));
```
