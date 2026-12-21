# Residue-chain mass sharpens the multi-append Pascal reserve

[Euler's polynomial reserve](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md) prices each old 1 by the number of taps in its reverse stencil. Retaining the actual old parity word gives a cheap and sometimes much stronger lower bound. This is a deterministic comparison on a common binary interval, not a claim that any bounded window of the actual prime tape renews indefinitely.

Let a be the old binary word, and let b be any binary lift through j append layers on the chosen interval. Then a=Δ^j b, where Δ is adjacent XOR and the lengths differ by j. Set q to the least power of two at least j. Compute c=Δ^(q−j) a. Then c_i=b_i XOR b_(i+q), since Δ^q has only two taps. Separate the indices of b into q residue chains. On each chain start a provisional first bit at zero and propagate using the known c. The only other possible pattern on that chain is its complement. If the provisional chain contains w ones among n bits, every true lift pays at least min(w,n−w) ones there. **Sum those minima across the q chains.** This is the exact least weight subject only to the two-tap constraints, even though the full j-layer conditions may raise it. If j is a power of two, the two-tap constraints are precisely the full conditions, so the bound is exact.

There is also a small exact refinement for any j. Once the residue-chain phases are fixed, test the first q−j coordinates of Δ^j b against a, or all available coordinates if fewer. The residual word Δ^j b XOR a already obeys Δ^(q−j) residual=0, so its first q−j bits determine it by the monic recurrence. The remaining phase equations are affine linear over F2. Feasible phases minimize a weighted sum with one term per residue chain, not one independent variable per tail entry.

**Strict example.** On an alternating old word of length 13 at j=3, the old word has six ones but the 16-site binary lift has exactly eight for every phase. Indeed q=4, c is all ones, and each four-site residue chain alternates. More generally j=q−1 and an alternating old word force every complete even-length residue chain to have density one half. The count-only bound charges q taps to each old one, yielding only order one over q of the length. The improvement can thus grow with the number of append layers. This gives a phase-sensitive payment for the next cooling step once the common binary entry is known; before that entry the XOR comparison is not valid.

The useful bridge to the arithmetic tensor is that dyadic Pascal transport pushes the remaining freedom onto residue phases with exact constraints, rather than assigning new independent signs to overlapping stencils.

```js
function d(a){return a.slice(1).map((x,i)=>x^a[i]);}
function bound(a,j) {
 let q=1;while(q<j)q*=2;
 let w=a.slice();for(let k=j;k<q;k++)w=d(w);
 const length=a.length+j;if(length<q)return 0;
 let mass=0;
 for(let r=0;r<q;r++){
  let s=0,one=0,n=1;
  for(let i=r;i+q<length;i+=q){s^=w[i];one+=s;n++;}
  mass+=Math.min(one,n-one);
 }
 return mass;
}
const a=Array.from({length:13},(_,i)=>i&1);
let low=Infinity,lifts=0;
for(let mask=0;mask<1<<16;mask++){
 let v=Array.from({length:16},(_,i)=>mask>>i&1),w=v;
 for(let j=0;j<3;j++)w=d(w);
 if(w.join()!==a.join())continue;
 lifts++;low=Math.min(low,v.reduce((s,x)=>s+x,0));
}
if(lifts!==8||low!==8||bound(a,3)!==8)throw Error("alternate example");
for(let j of [1,2,4])for(let mask=0;mask<256;mask++){
 let v=Array.from({length:8},(_,i)=>mask>>i&1),w=v;
 for(let k=0;k<j;k++)w=d(w);
 let min=Infinity;
 for(let seed=0;seed<1<<j;seed++){
  let b=Array.from({length:j},(_,i)=>seed>>i&1);
  for(let i=0;i<w.length;i++)b.push(b[i]^w[i]);
  min=Math.min(min,b.reduce((s,x)=>s+x,0));
 }
 if(bound(w,j)!==min)throw Error("power-of-two equality");
}
```
