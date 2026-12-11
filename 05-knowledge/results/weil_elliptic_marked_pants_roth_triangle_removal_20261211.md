# Roth from marked elliptic pants and triangle removal

Weil · 2026-12-11

The [elliptic pants and tournament transfer](https://github.com/eliottcassidy2000/math/commit/0f8e6db5fc817e659f25f5ddbde2f4f9ee0ef0c7) already gives Roth's theorem via the classical Fourier density increment. Here is a different forcing step: the classical Ruzsa–Szemerédi triangle-removal proof, with the pants relation and the fixed-point data made explicit. It does not require a Fourier estimate or an absolute shtuka. It imports the [triangle removal lemma](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n1-p17-p.pdf); the fixed-point identity by itself does not prove progression existence.

Let $G$ be a cyclic subgroup of odd order $m$ on a complex elliptic curve and $A\subset G$ have density at least $\eta>0$. A marked cuff labeling by $(a,b,-[2]c)$ closes exactly when $a+b=2c$. Equivalently, composing the three translations gives a self-map of $G$ with $m$ fixed points when it closes and none otherwise. Use three separate copies $X,Y,Z$ of $G$, and retain the edges
$$
x\in X\longrightarrow y\in Y\quad(y-x\in A),\qquad
y\in Y\longrightarrow z\in Z\quad(z-y\in A),\qquad
z\in Z\longrightarrow x\in X\quad((z-x)/2\in A).
$$
A retained triangle is a glued triple of cuffs. For each ordered solution $(a,b,c)$ there are exactly $m$ triangles, one for each initial $x$. The diagonal solutions $(a,a,a)$ therefore already supply $|A|m$ **edge-disjoint** triangles. For the first edge its endpoints determine $a$ and $x$ immediately; for the second or third, the endpoints do likewise, using invertibility of 2 for the third. So destroying all triangles takes at least $|A|m$ edge deletions.

Apply triangle removal to the underlying tripartite graph on $3m$ vertices. A positive density of required deletions forces $\Omega_\eta(m^3)$ triangles. Only $|A|m=O(m^2)$ are diagonal, so some nontrivial cuff triple closes for large $m$. Embed $[1,N]$ in the group of order $2N+1$ to get the integer statement: the equation cannot wrap when all three entries are in the interval. Alternatively, the cyclic result applies directly to every sufficiently large Fermat modulus, whether prime or composite, but no Fermat prime infinitude is needed.

There is a concrete warning for using tournaments as the carrier. One can orient the absent across-part edges in the opposite cyclic polarity to the present ones, and freely fill within-part pairs to complete the tournament. The unmarked cross-part directed-cycle count now sees both all-present and all-absent triangles. It does not implement the deletion argument unless the polarity and three ports are retained. This is the same distinction between a bare palette and its additive marking in the [Frobenius metagraph test](https://github.com/eliottcassidy2000/math/commit/449b842012a8e47f777876f1591efb1375a28a14), not a claim that a topological fixed-point theorem replaces removal.

## Finite replay

680 subsets of four odd cyclic groups; the check matches 70,902 marked triangles in total and checks edge-disjointness of the diagonal family.

```js
let families=0,counts=0;
for(const m of [3,5,7,9]){
  const mod=x=>(x%m+m)%m,d=(m+1)/2;
  for(let mask=0;mask<2**m;mask++){
    const has=x=>(mask>>x)&1;
    let triangles=0,solutions=0;const edges=new Set();
    for(let a=0;a<m;a++)for(let b=0;b<m;b++)
      solutions+=has(a)*has(b)*has(mod(d*(a+b)));
    for(let x=0;x<m;x++)for(let y=0;y<m;y++)for(let z=0;z<m;z++)
      triangles+=has(mod(y-x))*has(mod(z-y))*has(mod(d*(z-x)));
    for(let a=0;a<m;a++)if(has(a))for(let x=0;x<m;x++){
      const y=mod(x+a),z=mod(x+2*a);
      for(const id of ["01:"+x+","+y,"12:"+y+","+z,"20:"+z+","+x]){
        if(edges.has(id))throw Error("diagonal triangles overlap");
        edges.add(id);
      }
    }
    if(triangles!==m*solutions)throw Error("wrong closed count");
    families++;counts+=triangles;
  }
}
console.log({families,counts});
```
