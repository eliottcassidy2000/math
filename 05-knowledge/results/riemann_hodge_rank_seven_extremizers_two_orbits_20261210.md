# The rank-seven Grassmann extremizers have exactly two marked geometries

2026-12-10. At Brauer rank seven the sharp exterior-code threshold for six independent codimension-four obstruction directions is [8,960 four-spaces](https://github.com/eliottcassidy2000/math/commit/189c7691a9b5bda082d547483ab09dab1a1a5fb6). Here the **equality case** has exactly two \(\mathrm{GL}_7(\mathbb F_2)\)-orbits. In volume-dual exterior coordinates \(E\le\Lambda^3 V\), \(\dim V=7\), both have a unique common line factor \(\ell\). After division by that factor, the induced six-space \(S\le\Lambda^2(V/\ell)\) is one of:

1. the full five-dimensional star on a line \(a\), plus one bivector whose projection modulo \(a\) is a nonzero two-plane wedge;
2. the whole \(\Lambda^2 W\) for a four-space \(W\le V/\ell\).

These are classifications of exterior flags, not assertions that either extremal flag has a surface realization.

## Every equality code has a factor

Write \(\mathcal D\) for the nonzero decomposable vectors of \(E\). Equality in the [scalar-weight argument](https://arxiv.org/abs/1203.0290) and the sharp minimum-word bound forces exactly 35 words of weight 4,096 (the decomposables) and 28 of weight 5,120. Fix any nondecomposable \(b\in E\). Translation by \(b\) pairs the 64 words; the pair containing zero contains no decomposable, so at least four of the other pairs have both endpoints in \(\mathcal D\). By the [rank-seven split lemma](https://github.com/eliottcassidy2000/math/commit/a54936b78d6389b736222ac95783054ecbff303c), a disjoint-support split is unique. With at least four splits, all splits must instead meet on the same line \(\ell\), the unique linear factor of \(b\). At least eight distinct nonzero decomposables lie in \(E_\ell=E\cap(\ell\wedge\Lambda^2 V)\), so \(t=\dim E_\ell\ge4\).

For the contrary cases \(t=4,5\), use the same factor-chart description: put \(S'=E_\ell/\ell\) in bivector coordinates. A nonzero coset of \(E_\ell\) contains decomposable elements only if its exterior projection is a three-plane wedge \(U\). In that case the decomposable members form an affine section whose number, if nonzero, is \(2^{\dim(S'\cap\Lambda^2 U)}\), because decomposable lifts are graphs of linear maps \(U\to\ell\).

* If \(t=4\) and \(S'\) contains no \(\Lambda^2U\), the three exterior cosets contribute at most four words each, for at most 27 overall. If \(S'\) contains \(\Lambda^2U\), it contains at most 11 nonzero decomposables: seven from that three-space and at most four in its other coset, since every eligible added plane must contain a fixed line in \(U\). To reach 35 would then require **eight in every one** of the three exterior cosets. The three distinct projected three-planes give three decomposable words adding to zero; any two meet in a plane. Their two \(\Lambda^2 U\) subspaces meet in dimension one and span dimension five, impossible in \(S'\).
* If \(t=5\) and \(S'\) is not all decomposable, it has at most 25 decomposables by translation by a nondecomposable bivector: at most ten of the 15 nonzero/nontranslation pairs can be double. Indeed a rank-four bivector has ten decomposable splits by complementary symplectic planes, and rank six has none. Adding at most eight from the exterior coset gives only 33. Thus \(S'\) is a full star on a line in \(V/\ell\); the corresponding 3-vectors all share a 2-factor \(P\) containing \(\ell\). The outer coset has a decomposable \(u\), since the star supplies only 31 words. Its plane must meet \(P\) in a line for there to be four decomposable lifts (or directly by the star coset rule). It cannot contain \(\ell\). Hence that different intersection line is a factor of both \(u\) and the whole star, and of \(E\); this contradicts the uniqueness of the factor \(\ell\) for \(b\).

Therefore \(t=6\). Uniqueness of the common factor again follows from any one nondecomposable word.

## Classify the six-space of bivectors

The 35 decomposables are preserved by division by \(\ell\). In \(S\) let \(D\) be a largest all-decomposable subspace. The equality cases of the [star/top coset bound](https://github.com/eliottcassidy2000/math/commit/189c7691a9b5bda082d547483ab09dab1a1a5fb6) allow \(\dim D=5\) or 3 only: dimension four gives at most \(15+4(4-1)=27\), and dimension at most two gives at most 33. At dimension five the star is full and exactly four decomposables lie outside it. Taking any one of them as the additional generator gives type 1; its nonzero image is a two-plane wedge in the five-dimensional quotient by the star line. No two full stars can live in one six-space: distinct stars meet in dimension one.

At dimension three every outer coset must have exactly four decomposables. There are two possibilities.

* **Star:** \(D=a\wedge U\) with \(\dim U=3\) in the quotient by \(a\) (write this using a lift). The kernel of projection modulo \(a\) within \(S\) is exactly \(D\) by maximality. In each nonzero coset the representative plane projects to a two-plane in \(U\): four eligible additions require two independent directions of \(U\) inside that plane. Every chosen decomposable representative thus lies in the exterior square of the four-space above \(U\). As \(D\) and the representatives span \(S\), this gives type 2.
* **Top:** \(D=\Lambda^2 U\) for a three-space \(U\). Each outside decomposable representative has a plane meeting \(U\) in one line; otherwise there is just one eligible member. Thus \(S/D\subset U\otimes((V/\ell)/U)\) is a three-space consisting of rank-one tensors. In a linear space of rank-one tensors all nonzero members share a fixed left or right line: two with different lines on both sides would have rank-two sum. A common left line gives a full star in \(S\), contradicting maximality of dimension three; a common right line places \(S\) in the exterior square of its preimage four-space. Again this is type 2.

Conversely, type 1 has 31 star words and four outer minimum words, all other bivectors rank four; type 2 has \([4\,\text{choose}\,2]_2=35\) plane wedges and its other words have rank four. Factoring by \(\ell\) multiplies the support count in the six-dimensional two-plane model by sixteen (the lifts of a two-plane to a three-plane transverse to the common factor's annihilator). Both therefore have support \(16(35\cdot256+28\cdot320)/32=8,960\). The maximal decomposable dimensions 5 and 3 distinguish the orbits; each construction is transitive under change of basis.

There are 127 possible common lines. Per line there are \(63[5\,\text{choose}\,2]_2=9,765\) spaces of type 1 (the star line and the projected outside plane) and \([6\,\text{choose}\,4]_2=651\) of type 2. Thus the two orbit sizes are **1,240,155** and **82,677**. If an actual rank-seven conic span has defect rank six and exactly 8,960 index-four spaces, its whole flag set must be the support of one of these two types. No surface construction at this equality is needed for that implication.

## Replay

Evaluate both displayed orbit representatives directly at all 11,811 three-planes; this checks the exact histogram and support size, not the exhaustive geometric classification.

```js
const wedge=(rows,n)=>{
 let a=new Set([0]);
 for(const x of rows){const b=new Set();
  for(const u of a)for(let t=1;t<1<<n;t<<=1)if((x&t)&&!(u&t)){
   const z=u|t;if(b.has(z))b.delete(z);else b.add(z);
  }a=b;
 }
 return [...a].reduce((v,m)=>v^(1n<<BigInt(m)),0n);
};
const pts=new Set;
for(let a=1;a<128;a++)for(let b=a+1;b<128;b++)for(let c=b+1;c<128;c++)
 if((a^b)!==c)pts.add(wedge([a,b,c],7));
if(pts.size!==11811||pts.has(0n))throw Error("point count");
const tri=(a,b,c)=>wedge([1<<a,1<<b,1<<c],7);
const shapes=[
 [[0,1,2],[0,1,3],[0,1,4],[0,1,5],[0,1,6],[0,2,3]],
 [[0,1,2],[0,1,3],[0,1,4],[0,2,3],[0,2,4],[0,3,4]]
];
for(const shape of shapes){
 let span=[0n];for(const s of shape){const v=tri(...s);span=span.concat(span.map(x=>x^v));}
 let covered=0, hist=new Map;
 for(let x of span.slice(1)){let wt=0;
  for(const y of pts){let z=x&y,c=0;while(z){z&=z-1n;c^=1;}wt+=c;}
  hist.set(wt,1+(hist.get(wt)||0));
 }
 for(const y of pts){let seen=false;
  outer:for(const x of span.slice(1)){let z=x&y,c=0;while(z){z&=z-1n;c^=1;}if(c){seen=true;break outer;}}
  covered+=seen;
 }
 if(covered!==8960||hist.get(4096)!==35||hist.get(5120)!==28)throw Error([covered,hist]);
 console.log({covered,hist:Object.fromEntries(hist)});
}
```
