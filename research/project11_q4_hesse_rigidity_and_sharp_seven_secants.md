# Seven mixed secants rigidify the q=4 Hesse lift

The [four exterior compatibility triangles](https://github.com/eliottcassidy2000/math/blob/4bdc837b2e82024f492a68daf81abeab9b3c1ff1/research/project11_q4_unital_exterior_compatibility_four_triangles.md) are not an accident of choosing one lift. **Every lift of the nine marked unital points preserving their 12 secants is projectively the Hesse chart**, at each precision in W(F4), with a projectivity reducing to the identity. Thus the three-exterior upper bound and the loss of 54 incidences on extending to all twelve exterior points apply to any such marked lift, not just the original coordinates. This assumes the nine points and incidences are preserved; it is not a tradeoff classification after sacrificing them.

## Multiplicative normalization

The three same-family secants have independent normals in residue, hence over W(F4)/2^n as well. A projectivity reducing to the identity makes them the coordinate lines. Write the points as (1,−a_i,0), (0,1,−b_j), (−c_k,0,1), for i,j,k∈Z/3, indexed by their prescribed cube-root residues. All parameters are units. A mixed secant with k=−i−j survives exactly when

    a_i b_j c_(−i−j) = 1.

Use diagonal scaling reducing to the identity to set a_0=b_0=1. The five equations on i=0 or j=0 give c_0=1, a_i=b_i=c_(−i)^(-1). The equations at (1,1) and (1,2) give a_2=a_1² and a_1³=1. The derivative of t³−1 is a unit at every residue cube root, so the prescribed residue of a_1 determines its unique lift at each precision. All remaining mixed secants now follow. The same exact argument runs over W(F4).

## Which seven mixed secants suffice?

Partition the nine addresses (i,j) into the three transversals j−i=d in Z/3. Every transversal contains each i, j and k exactly once. Therefore the products of the three mixed left-hand sides are equal, one per transversal. If the two omitted addresses belong to **different** transversals, the fully included transversal sets this common product to 1, and each missing equation follows separately. Exactly 27 of the 36 seven-address sets work.

If both omitted addresses lie in the **same** transversal, the other two transversals give a redundant relation on the seven retained constraints. Already modulo 4 write each parameter as its Hesse value times 1+2x with x∈F4. The normalized space a_0=b_0=1 now has dimension seven. Full equations have no nonzero solution in this normalized space, by rigidity. The seven retained equations have rank at most six, so they admit a non-Hesse solution modulo 4. Omitting any three mixed addresses also leaves some non-Hesse solution, by dimension. Thus seven is sharp, and the missing-address test above is both necessary and sufficient. Keeping eight always suffices.

The obstruction is residue-incidence rigidity, not the [degree-60 off-axis tradeoff](https://github.com/eliottcassidy2000/math/blob/50286d877cbb0e1a20a8d04f6e8db715125e749b/research/project11-degree60-axis-mixed-face-tradeoff.md). It gives a different quantitative seam: just nine core labels and ten of their twelve marked lines (three axis lines plus seven rightly placed mixed lines) already force the whole characteristic-two obstruction at the next digit.

## Replay (rank checks over F2, unchanged over F4)

```js
function rank(a){a=[...a];let r=0;for(let k=0;k<9;k++){const z=a.findIndex((x,i)=>i>=r&&(x>>k&1));if(z<0)continue;[a[z],a[r]]=[a[r],a[z]];for(let i=0;i<a.length;i++)if(i!==r&&(a[i]>>k&1))a[i]^=a[r];r++;}return r;}
const keys=[],bits=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++){keys.push((j-i+3)%3);bits.push((1<<i)|(1<<(3+j))|(1<<(6+(6-i-j)%3)));}
if(rank(bits)!==7)throw Error("full rank");
const histogram={};for(let i=0;i<9;i++)for(let j=i+1;j<9;j++){const r=rank(bits.filter((_,k)=>k!==i&&k!==j));if(r!==(keys[i]===keys[j]?6:7))throw Error([i,j,r]);histogram[r]=(histogram[r]??0)+1;}
console.log(histogram);
```
