# Shared tensor seams: two-unit locality by exterior compression

[Hadamard's shared-seam theorem](https://github.com/eliottcassidy2000/math/blob/0c2a1ca114f25227344a4e5b6c76b895f2035ed6/05-knowledge/results/hadamard_gilbreath_tensor_multiaxis_seam_one_unit_locality_20261212.md) holds with **two units** of slack, not just one. The extra step is a strict boundary-preserving compression, not a better charge bound on a single triangle.

## Model and result

In the ternary pure-tensor block of binary two-dimensional factors, an arm varies on all shared axes J and on its own private set; the private sets are pairwise disjoint. All other coordinates are frozen at the common background. A coordinate triangle is the three-point line varying one axis. Use characteristic two for chains, with cost equal to the number of lines. Let B be a target supported in the union of the arms, and L the sum of the separate minimum interior costs, with each arm's induced seam chain left free.

**If the ambient minimum is at most L+2, every minimum fill lies in the arm charts.** Thus min-plus gluing of the full seam masks by XOR also computes the exact number of minimum fills in this window. In particular when the parity of B agrees with L, the extension covers the first nonzero possible excess. This applies to the two-axis multi-port setting as well as the one-axis setting; it does not assert anything about occurrences of prime patterns.

Use Hadamard's random contractions: a line outside the charts that varies a nonshared axis costs at least half a unit of lost total interior charge. All other lines lose nonnegative charge. Thus at most **four** exterior lines varying nonshared axes can occur. Call these off-lines. Each lies at a fixed shared tuple and has at least two points outside the union of the arms. Indeed, if it contained two chart points differing only in its varying coordinate, some arm would contain the whole line: an arm not owning that axis requires the background symbol there, and an arm owning it imposes no condition on that symbol. A line on a shared axis is exterior exactly when its whole fixed outside tuple is exterior.

## Small cancellation lemma

A nonempty set of at most three off-lines cannot have empty exterior boundary. To see this, at each exterior point pair the incidences of the participating lines if the boundary is zero. The resulting graph on the lines has degree at least two at each vertex and is simple (two different lines share at most one point). A triangle in this graph would give three different pairwise intersections: two pairings incident to one line concern distinct points on that line. Those three points would be pairwise at Hamming distance one and therefore collinear, contradicting the distinct lines. For the same reason, a set of exactly four off-lines with empty exterior boundary makes a four-cycle. Its intersections form an axis-aligned rectangle: every varying coordinate must be used at least twice on a closed walk and consecutive axes differ, so the two axes alternate. Its four lines have the same boundary as the two other coordinate lines in their 3-by-3 plane (the XOR of all six lines in that plane is zero). This compression need not use local lines, since it strictly shortens an ambient minimum.

## Exterior shared lines cannot occur either

Group the exterior shared-axis lines by their fixed outside tuple. In a minimum each nonempty group has nonempty boundary; otherwise delete it. Write its boundary as a subset of shared positions. Its pure-tensor XOR vanishes, so it has at least three positions. Each used shared position needs an off-line there to cancel the exterior boundary. Thus the union of group boundaries has only three or four positions. All nonempty group boundaries must be the **same** set D: two distinct zero-sum triples inside four points would leave a zero-sum pair, and a triple inside a zero-sum four-set would leave a zero-sum singleton. (The pure flags are nonzero and distinct.)

It follows that the exterior mask on the private/unused coordinates is the same mask P at every position of D. One position has exactly one off-line, since there are at most four off-lines. Every other position of D has one or two. The small cancellation lemma applied to the symmetric difference with the single off-line, after forgetting shared coordinates, shows that every position uses **the same single off-line**. Its exterior support is P, and at most one point of the line is local.

Delete these copies of the off-line and *all* exterior shared-axis lines. If the off-line has a local third point, copy the shared-axis filling of D from any one deleted exterior layer to this single local layer. If it has no local point, add nothing. This preserves the complete boundary and strictly shortens the fill. So no exterior shared-axis lines occur. With none, the off-lines must have empty exterior boundary, and zero, one, two, three or four were allowed. The small cancellation lemma and rectangle compression leave only zero.

At slack three the contraction budget permits six off-lines. The uniform-mask and single-line argument above no longer covers that case.

## Replay

The proof is all-order. This finite replay checks the cancellation lemma on 64,407 sets of two to four off-lines in four small layouts (21 compressible squares), and 170 three-position ribbon compressions. It includes one or two shared axes, an arm with two private axes, and an unused axis.

```js
for (const [d,J,groups] of [[3,1,[[1],[2]]],[4,2,[[2],[3]]],[4,1,[[1,2],[3]]],[4,1,[[1],[2]]]]) {
  const n=3**d, steps=Array.from({length:d},(_,i)=>3**i), size=3**J;
  const digit=(w,i)=>Math.floor(w/steps[i])%3, bit=w=>1n<<BigInt(w);
  const local=w=>groups.some(g=>steps.every((_,i)=>i<J||g.includes(i)||!digit(w,i)));
  const off=Array.from({length:size},()=>[]), extSeam=[];
  for(let a=0;a<d;a++)for(let w=0;w<n;w++)if(!digit(w,a)){
    const v=[w,w+steps[a],w+2*steps[a]], x=v.reduce((z,u)=>z^bit(u),0n);
    const p=v.filter(u=>!local(u)).reduce((z,u)=>z^bit(u),0n);
    if(p===0n)continue;
    if(a>=J)off[w%size].push([x,p]); else extSeam.push([w-w%size,x]);
  }
  let combos=0, squares=0, paired=0;
  const others=Array.from({length:n},(_,w)=>w).flatMap(w=>steps.flatMap((s,a)=>
    !digit(w,a)?[bit(w)^bit(w+s)^bit(w+2*s)]:[]));
  const small=new Set([0n,...others]);
  for(const x of others)for(const y of others)small.add(x^y);
  for(const L of off) {
    const sing=new Set(L.map(([x,p])=>p));
    if(sing.size!==L.length)throw Error("single ambiguity");
    function scan(k,i,x,p){
      if(k>=2){
        combos++;
        if(k===2&&sing.has(p))throw Error("one versus two");
        if(!p){
          if(k<4||!small.has(x))throw Error("short exterior cycle");
          squares++;
        }
      }
      if(k===4)return;
      for(let j=i;j<L.length;j++)scan(k+1,j+1,x^L[j][0],p^L[j][1]);
    }
    scan(0,0,0n,0n);
  }
  // All one-layer three-position excursions: identical off-lines on
  // each position require ≥2 exterior layers, and the ribbon compresses.
  for(const [base,x] of extSeam){
    const marks=Array.from({length:size},(_,u)=>u).filter(u=>x&bit(base+u));
    for(const [l,p] of off[0])if(p&bit(base)){
      const shift=(z,u)=>z<<BigInt(u);
      const slice=marks.reduce((z,u)=>z^shift(l,u),0n);
      const exterior=marks.reduce((z,u)=>z^shift(p,u),0n);
      if(!small.has(slice^exterior))throw Error("ribbon doesn't compress");
      paired++;
    }
  }
  console.log({d,J,groups,combos,squares,paired});
}
```
