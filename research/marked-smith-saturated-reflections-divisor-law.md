# The saturated height-two boundary is a divisor law

Use the [marked reflection graph](https://github.com/eliottcassidy2000/math/blob/eb4b60033c188ab97cd9abeda4c20b8b3d19f993/research/marked-smith-second-height-reflection-graph.md). Let the primitive torsion order g be even and let the nonempty set D of height-two gaps have r elements. The earliest possible area deficit for this r is 3g/2−1+r, where the number of retained height-one sites saturates at g/2. The following counts **all r** at saturation whenever δ<2g (and also counts the solutions with higher layers prescribed full outside that band). This complements [Hadamard's two-reflection count](https://github.com/eliottcassidy2000/math/blob/7bc3de41a63a6519211fbecd2aff66115a39c413/research/marked-smith-torsion-height-two-reflection-counts.md) and [Neményi's whole-band sumset enumeration](https://github.com/eliottcassidy2000/math/blob/8ba2f9e8c9c643feee908a01876cd827691fed03/research/marked-smith-torsion-deficit-first-sumset-layers.md).

For h∈D set d=gcd(g,{x−h:x∈D}). The saturated count for this specific D in the unmarked case is 2^(d/2) if d is even and h is odd, and zero otherwise. Indeed a reflection τ_x: u↦x−u sends the g/2 retained sites B onto their exact complement, not just into it. Therefore every product τ_xτ_h fixes B. These translations generate the multiples of d; B is the pullback of a subset of Z/d. Conversely every choice of one point per reflection pair on Z/d is a solution. The quotient reflection is fixed-point-free exactly under the two stated conditions. If there are required sites at height one, project them first; reject if both members of a pair are required, and otherwise remove one binary choice per forced pair. A height-two mark in D makes the count zero.

In the unmarked case, the number of named r-subsets D with prescribed (even) d and odd residue is
```
sum_{d|e|g} μ(e/d) (e/2) binom(g/e,r).
```
The term before inversion counts choosing r sites in one of e/2 odd classes mod e. Multiply by 2^(d/2) and sum over even d|g to get the full saturation boundary. A generator at height ≥3 is never a restriction because those layers are full. A reflection on the original g symbols can have no fixed points and still become invalid in the common quotient: g=12 and D={1,4} gives d=3, for example. More sharply, even with every individual reflection fixed-point-free, simultaneous compression matters: at g=12 both D={1,3} and D={1,7} pass that test, but give d=2 and d=6, hence two versus eight completions. This is a finite marked Smith model, not a computation of the selected Lean quotient.

Replay compares every nonempty D for even g through 12 with exact subset enumeration (5,454 cases).
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;let checked=0;
for(let g=2;g<=12;g+=2){
const masks=Array.from({length:1<<g},(_,m)=>Array.from({length:g},(_,i)=>i).filter(i=>m>>i&1));
let count=new Int32Array(1<<g);
for(const B of masks)if(B.length===g/2){
 let sum=0;for(const x of B)for(const y of B)sum|=1<<((x+y)%g);
 let A=((1<<g)-1)^sum;
 for(let D=A;D;D=(D-1)&A)count[D]++;
}
for(let m=1;m<masks.length;m++){
 const D=masks[m],h=D[0],d=D.reduce((a,j)=>gcd(a,j-h),g);
 if(count[m]!==((!(d%2)&&h%2)?2**(d/2):0))throw Error([g,D,count[m]]);
 checked++;
}
}console.log(checked);
```
