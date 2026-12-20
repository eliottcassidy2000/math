# Three root-dependent anchors can fail over a large square field

[Euler's even-extension calculation](https://github.com/eliottcassidy2000/math/blob/c9bac348df7d6ebf839656f8a56196f15de272d1/research/euler-elliptic-three-anchor-odd-extension-degrees.md) finds a formal collision in one three-anchor recipe. It is an actual collision on ordinary elliptic curves. More strongly, over F_(43²) **no** three-anchor color-local board suffices, even if the recipe can use the root count. Four are necessary and sufficient by [Shannon's four-anchor construction](https://github.com/eliottcassidy2000/math/blob/e5ad8a5fd48525d4fe42301ebf751056ed58b2fb/research/shannon-one-triangle-elliptic-four-and-seven-anchors.md). The obstruction uses a finite census of anchor signatures, not a search through curves over a square field.

## Realizing the marked menus

Use the [Waterhouse trace existence theorem](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17) and [Voloch's ordinary group-structure theorem](https://www.numdam.org/item/10.24033/bsmf.2107.pdf#page=2). For odd q=p^s, every integer |a|≤2√q prime to p occurs, and for N=q+1−a its ordinary isogeny class admits a cyclic group of order N. Thus odd a can be used with zero rational roots of the short Weierstrass cubic, and even a with exactly one: the roots correspond to the nonzero rational 2-torsion. Moreover, if 4 divides N, choose the 2-primary exponents 1 and v₂(N)−1 while taking cyclic factors at every other prime; Voloch's bound holds because 2 divides q−1. That realizes exactly three roots. These subsets of actual inputs already suffice for a lower bound on every recipe. No use is made of crypto parameters, group-solving algorithms, or any global rank assertion.

For the formal collision in Euler's particular recipe at q=Q², Q=p^m, p≥43, choose the sign s with 2sQ≡1 mod 3. The traces (4−5sQ)/3 and −(sQ+1)/3 are integral, odd and even respectively, within Hasse, and nonzero modulo p. Thus cyclic ordinary representatives give the required root counts 0 and 1 for every such square q. At q=43² both alternate placements of that recipe also collide on ordinary traces:
```
b    zero-root trace    one-root trace
0          −73                 24
1           73                 14
2          −69                  4
```
The next certificate excludes all other mask designs too, not just these three.

## Exact finite signature check

The board is precisely the [Gauss color-local model](https://github.com/eliottcassidy2000/math/blob/924b371af74d21ba2c6658c27afa58c02827ec1f/research/gauss-elliptic-three-root-dependent-anchors-prime-fields.md): any fixed regular shore, three anchor masks choosing color classes, and any anchor tournament. All one-anchor counts depend only on the mask size by regularity. Choosing sorted masks loses no possibility because anchor labels can be permuted while all eight orientations are tested. Encoding by root count means choosing one recipe in each of the three classes. Each must be injective on its actual ordinary menu, and the three image sets must be pairwise disjoint. Padding with sink anchors excludes fewer anchors as well.

~~~js
function profiles(p) {
  const q=p*p;
  return [0,1,3].map(r=>{
    let ks=[], reps=new Map();
    for(let t=-2*p;t<=2*p;t++) {
      if(t%p===0 || (q-r-t)%2 || (r===3 && (q+1-t)%4)) continue;
      ks.push((q-r-t)/2);
    }
    for(let i=0;i<8;i++)for(let j=i;j<8;j++)for(let k=j;k<8;k++)
    for(let o=0;o<8;o++){
      let M=[i,j,k];
      let T=new Set(ks.map(K=>{
        let sizes=[K,r,q-K-r], size=m=>sizes.reduce((s,v,c)=>s+v*((m>>c)&1),0);
        let c=(o===2||o===5)?1:0,e=0;
        for(let m of M){let d=size(m);c+=d*(q-d)/2}
        for(let a=0;a<3;a++)for(let b=a+1;b<3;b++,e++)
          c+=size((o>>e)&1?M[a]&~M[b]:M[b]&~M[a]);
        return c;
      }));
      if(T.size===ks.length)reps.set([...T].sort((x,y)=>x-y).join(),T);
    }
    return [...reps.values()];
  });
}
const disjoint=(a,b)=>[...a].every(x=>!b.has(x));
const can=p=>{
  const [A,B,C]=profiles(p);
  return A.some(a=>B.some(b=>disjoint(a,b)&&C.some(c=>disjoint(a,c)&&disjoint(b,c))));
};
if(profiles(43).map(a=>a.length).join()!=="1,9,82" || can(43))throw Error("replay");
const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
if(primes.filter(p=>!can(p)).join()!=="13,17,23,31,41,43,47,83,89")throw Error("square census");
~~~

These nine square fields all have exact minimum four. For the other fields listed, this particular lower-bound census tests only the ordinary menu, so it makes no upper-bound claim. In particular the even-extension issue is not merely an unused Hasse witness or an isolated small prime-field anomaly.
