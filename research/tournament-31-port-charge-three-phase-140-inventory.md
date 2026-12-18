# One clock of mod-33 phase separates the final 140 inventory

For the remaining physical named-reserve profile (47,47,46) up to rotation, choose the reference with mixed types (XXY,YYZ,ZZX) of counts (4,5,6). The [previous physical exclusions](https://github.com/eliottcassidy2000/math/blob/6168c3f072ed154df2806b88488ba7594d2efd33/research/shannon-named-steiner-140-excludes-three-seven-five.md) leave that profile alone. The scalar checksum on its 15 legal signatures does not require a coupled search: the surviving inventories are one exact Cartesian product of sizes 5×11×20, giving **1,100 per rotation**.

Let (x,y,z) be the charges of the singleton ports, respectively of the mixed types XXY, YYZ, ZZX, in their own singleton layer coordinates. For each mixed type, its two repeated-color edges have total weight a fixed multiple of its singleton edge's weight modulo 33: the factors are 5,20,23 in that order. This follows from checking one representative of each of the five signatures in each group, using weights (1,−2,4,−8,16). In particular the pairs (port, majority) are:

    XXY: (−8,−7), (1,5), (16,14), (−2,−10), (4,20)
    YYZ: (−8,5), (−2,−7), (1,20), (4,14), (16,−10)
    ZZX: (1,−10), (−2,20), (4,−7), (16,5), (−8,14).

Therefore the needed full-layer charges satisfy

    5x+z=11, x+20y=11, y+23z=11  (mod 33).

Their only solutions are (0,22,11), (11,0,22), and (22,11,0): the coefficient of x after elimination vanishes mod 3 but is a unit mod 11. A singleton port weight is always 1 mod 3. Hence the (4,5,6) counts choose **only (22,11,0)** in this reference, so the three multisets of ports can be chosen independently with those target charges.

```js
const W=[1,-2,4,-8,16],mod=x=>(x%33+33)%33;
function count(k,res){
 let total=0;
 function rec(i,left,sum){
  if(i===4){if(mod(sum+left*W[i])===res)total++;return;}
  for(let j=0;j<=left;j++)rec(i+1,left-j,sum+j*W[i]);
 }
 rec(0,k,0);return total;
}
if(String([count(4,22),count(5,11),count(6,0)])!=="5,11,20")throw Error("charge");
```

This factors the scalar frontier, not the physical exact cover. The port graphs still need the same vertex boundary in the *same* coordinates, mixed triangles must not collide, and the three forced progression fills must be nonnegative. The three named charge registers can be enumerated independently but cannot be physically glued independently.
