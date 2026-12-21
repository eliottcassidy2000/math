# One missing quartic plane: primitive replacement and Hamming-distance projector law

[Hardy's sparse-box result](https://github.com/eliottcassidy2000/math/blob/7df76d084aa51803acdb63f1391a9907a85e11f9/research/hardy-hodge-fermat-sparse-phase-sets-ruling-saturation.md) makes the ruling a new primitive direction after deleting one vertex of the antipodal quartic box. The [full box projector law for higher degrees](https://github.com/eliottcassidy2000/math/blob/bcb2d332494a6951c5c58deaa508892d5ec16930/research/heraclitus-hodge-antipodal-ruling-projector-all-even-degrees.md) had no quartic extra line. In the one-deletion case, a closed Hamming-distance formula prices that line exactly.

On a complex quartic of dimension 2k in the Fermat model, set r=k+1, H=h^k, let the r-cube planes be L_v and delete L_o. Let M be the saturated full box lattice, L' the old span of H and the 2^r−1 remaining planes. All antipodal phases in each pair map to the same quadric phase. The chosen ruling pullback A equals the sum of the entire box, so adjoining A to L' restores M, and A may replace L_o in its integral basis.

The primitive integral orthogonal class is
```
t = Σ_v 3^(r−dist(o,v)) L_v − 4^(r−1) H,
abs(t²) = 3^r · 2^(3r−2).
```
Indeed for the plane Gram H-border, the Schur complement is −B^tensor(r)/4 with B=[[-3,1],[1,-3]]. Its inverse is −4·(B^−1)^tensor(r), where B^−1=[[-3,-1],[-1,-3]]/8. The o-column of the full inverse Gram has these plane coordinates and has H coordinate −one quarter of their sum. Multiplying by (−1)^(r+1)·8^r/4 yields exactly t. The coefficient at the opposite plane is 1, so primitive saturation of M proves t is primitive in ambient cohomology. Its only nonzero pairing among the original named classes is (t,L_o)=(−1)^(r+1)2^(3r−2), yielding the square and the gluing index [M:L'+Zt]=3^r.

For the exact line projector, the full ambient denominator is Q=3^r·2^(3r−2). With the H pairing free it stays Q, because its numerator coefficient 4^(r−1) is coprime to 3^r. With the H pairing pinned to zero and the old planes pinned except a set F of free ones, it is
```
2^(3r−2) · 3^j,   j=max({dist(o,v): v∈F} ∪ {0}).
```
Here the ruling pairing remains free, and its coefficient in t is 3^r in the basis using A instead of the missing plane. The other free plane coefficients in that basis are 3^(r−dist(o,v))−3^r, with 3-adic valuation r−dist(o,v). Saturation and unimodularity give independent integer pairing registers, so taking their gcd is sharp. With every old pairing pinned this leaves 2^(3r−2); an unpinned antipodal plane restores the full denominator. In the quartic fourfold r=3, the square, fully pinned denominator, and gluing index are **3456, 128, 27**.

```js
for(let r=2;r<=8;r++){
 let n=2**r,H=-(4n**BigInt(r-1)),K=(-1n)**BigInt(r+1)*8n**BigInt(r)/4n;
 const w=u=>{let s=0;while(u){u&=u-1;s++;}return s;};
 const a=Array.from({length:n},(_,i)=>3n**BigInt(r-w(i)));
 if(4n*H+a.reduce((s,b)=>s+b,0n)!==0n)throw Error("H");
 for(let j=0;j<n;j++)if(H+a.reduce((s,b,i)=>s+b*(1n-(-3n)**BigInt(r-w(i^j)))/4n,0n)!==(j?0n:K))throw Error("plane");
}
```

These are exact named lattice calculations on the Fermat model. No pinned residue or general deformation statement follows.
