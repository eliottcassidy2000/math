# Number scout: seven, from link extension to three older sessions

Starting point: [Riemann's seven-neighbor extension](https://github.com/eliottcassidy2000/math/blob/6e4d8e233719789d57e2de9d6d193be7b0d34cbb/05-knowledge/results/riemann_erdos151_seven_degenerate_sharp_link_extension_20261212.md). Every precolored triangle-free link on at most seven vertices extends; there is an eight-vertex fixed-color obstruction. This is not a counterexample to Erdős #151.

* [October: knight tori](https://github.com/eliottcassidy2000/math/blob/c76dac97681b4ec10300978fff056ac21f246f31/01-canon/theorems/THM-4552-exceptional-knight-tori-six-is-a-two-place-product-seven-is-a-paley-torus.md). Seven is the first nontrivial side length at which the four knight directions become pairwise transversal: their pair determinants have absolute values 3, 4 and 5. That suggests separating link topologies from their colored feasibility and testing the symmetry classes instead of treating eight neighbors as one obstruction.
* [July: a seven-sector Fourier kernel](https://github.com/eliottcassidy2000/math/blob/36db4c794c9fef43ba1713cb2c2fdb1858555c17/01-canon/theorems/THM-699-support6-kernel-is-a-root-of-unity-permanent.md). One sector is set aside and inclusion–exclusion forces the other six to be used exactly once, producing a 6×6 permanent. This is an exact example of a global support condition emerging after retaining individual slots; for link feasibility one can likewise count all valid assignments rather than just marginal extensions, though the permanent itself does not transfer.
* [August: a weight-seven Newton model](https://github.com/eliottcassidy2000/math/blob/f03959e4f9d261ed0b6905fc9ea4dd59a871eb85/01-canon/theorems/THM-4045-live-two-three-max-seven-hidden-elliptic-tail-no-go.md). Two rational components meet at seven nodes, but a separate elliptic tail is needed to rule out the weight-seven case on the named planar Jacobian seam. Adding a weight-eight term changes the face. The analogue worth testing here is which information disappears under suppressing the degree-two paths, not an equivalence between Newton faces and links.

## A literal link test
Take Riemann's eight-vertex topology (K4 with two opposite edges subdivided twice). Among all 1,024 link colorings, exactly six fail to extend. Each of those six is isolated in the ten-dimensional color cube: flipping **any** one of the ten link colors repairs the isolated extension problem. This prices recoloring an isolated link only; the same flip can create a monochromatic triangle elsewhere in the old graph. A useful next check would mark which of the ten color flips are forbidden by attached exterior triangles and ask whether all ten can be blocked while allowing no alternative recoloring.

```js
const E=[[0,1],[2,3],[0,3],[1,2],[0,4],[4,5],[5,2],[1,6],[6,7],[7,3]];
const bad=[];
for(let c=0;c<1024;c++){
 let ok=false;
 for(let a=0;a<256&&!ok;a++)
  ok=E.every(([x,y],j)=>((a>>x&1)!==(c>>j&1))||((a>>y&1)!==(c>>j&1)));
 if(!ok)bad.push(c);
}
if(bad.join()!=="291,300,303,720,723,732")throw Error("bad counts");
for(const c of bad)for(let i=0;i<E.length;i++)if(bad.includes(c^(1<<i)))throw Error("not isolated");
console.log(bad);
```
