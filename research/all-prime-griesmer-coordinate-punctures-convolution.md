# Coordinate punctures meet the binary Griesmer length over every prime

For rank k≥2, put M=2^(k−1) and let G_k(d)=Σ_(i=0)^(k−1) ceil(d/2^i). There is a single integral bank with G_k(d) lines and hyperplane margin at least d **at every prime** whenever

    d > (floor(k/2)−1) M.

More generally set t=ceil(d/M), δ=tM−d. The construction works whenever the integers j+1 for the set bits j of δ can be packed into t bins each of capacity k. In rank six this proves the exact budget at **every d≥37** (the uniform displayed bound alone gives d≥65). It makes no nonexistence assertion for unpackable small d.

This extends the high-margin part of the [rank-five certificates](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cbedfb4d58571393f64a217bf9c648406aa07dca/sources/robust-integral-lattice-gluing-exact-rank-five.md) without any odd-prime case list or bound on determinant size. The binary construction is of [Solomon–Stiffler type](https://ntrs.nasa.gov/api/citations/19720018557/downloads/19720018557.pdf#page=56); the claim here is that these **same coordinate-punctured 0–1 columns** work in every field, not a separate code over each field.

## A field-independent puncture inequality

Start with all nonzero Boolean columns of rank k. Remove the nonzero coordinate subcube on each of several disjoint coordinate sets of sizes l_i≥1. Every nonzero linear form on the remaining columns has at least

    2^(k−1) − Σ_i 2^(l_i−1)

nonzero values, over any field. A rank bound on individual minors is not used. The delicate point is that, in odd characteristic, a removed subcube can have **more** than half its evaluations nonzero. One cannot simply subtract binary distances.

Group coordinates by the removed sets, and add an unremoved block of leftover coordinates when needed. For an active block (one on which the linear form is nonzero), write its value histogram as f, with total a and zero bin α≥1. Each bin is at most a/2, by pairing the two values of an active coordinate. Define its zero deficit Δ_f=a/2−α≥0. For another active histogram g with total b and zero bin β, the zero bin of their convolution is Σ_s f(s)g(−s). Its s≠0 part is at most

    (a/2)(b/2) + (a/2−α)(b/2−β).

Indeed the decreasing vector of nonzero-site masses for f is majorized by (a/2,a/2−α,0,…), and the analogous statement holds for g; sorting, then summation by parts, bounds the scalar product. Equivalently, for fixed sorted weights the optimizing mass fills the largest bin to its cap before using the next. Including the s=0 term αβ gives

    Δ_(f*g) ≥ α Δ_g + β Δ_f ≥ Δ_f + Δ_g.

The merged histogram retains a half-mass bin cap, and its zero bin is at least one, so induction applies. Inactive blocks just multiply the deficit by their positive cardinality; individually they have nonpositive deficit and cannot spoil the inequality. Hence the full cube's zero deficit is at least the sum of deficits of the removed blocks. Subtract their actual nonzero counts, 2^(l_i−1)+Δ_i, and the claim follows. Inclusion or omission of the origin does not change the nonzero count.

## Exact bank size

Use t copies of the cube. For each 1-bit j of δ, place one puncture of dimension j+1 in the assigned copy and use disjoint coordinate blocks within that copy. The loss bound is Σ_j 2^j=δ, and the number of columns removed is Σ_j(2^(j+1)−1). Since

    G_k(tM−δ) = t(2^k−1) − Σ_(i=0)^(k−1) floor(δ/2^i)
              = t(2^k−1) − Σ_(set bits j of δ)(2^(j+1)−1),

the bank attains the length. Optimality is binary Griesmer: at a minimum-weight codeword of weight w, puncturing its support gives a dimension-one-smaller residual code of minimum distance ≥ceil(w/2), since the two lifts differing by this word have total weight 2s+w where s is the residual weight. Iteration gives the bound with w≥d. For the stated uniform threshold, pair block sizes j and k−j among 1,…,k−1, with one solitary k/2 when k is even. This packs all possible sizes into floor(k/2) bins. At k=6 two-bin packing fails only at d∈{33,34,35,36} in the interval 33,…,64 (checked below); all larger d have at least three bins.

## Exact replay

The tests enumerate every disjoint coordinate-block size multiset through rank six, against every projective linear form over F₂,F₃,F₅,F₇. The theorem itself has no field-size restriction.

```js
function check(k,p,parts){const B=[];let t=0;for(const j of parts){B.push(((1<<j)-1)<<t);t+=j;}
 const m=(1<<(k-1))-parts.reduce((s,j)=>s+(1<<(j-1)),0);
 const S=Array.from({length:(1<<k)-1},(_,i)=>i+1).filter(v=>B.every(b=>(v&b)!==v));
 let mn=S.length;
 for(let u=1;u<p**k;u++){let U=Array.from({length:k},(_,i)=>Math.floor(u/p**i)%p);if(U.find(x=>x)!==1)continue;let c=0;for(const v of S)if(U.reduce((a,x,i)=>a+x*(v>>i&1),0)%p)c++;if(c<m)return [k,p,parts,m,U,c];mn=Math.min(c,mn);}
 return [m,mn];
}
function parts(k,a=1){let z=[[]];for(let j=a;j<=k;j++)z.push(...parts(k-j,j).map(L=>[j,...L]));return z;}
let tested=0;
for(let k=2;k<=6;k++)for(const L of parts(k))for(const p of [2,3,5,7]){
 if(check(k,p,L).length!==2)throw Error([k,p,L]);tested++;
}
if(tested!==288)throw Error(tested);
function fit(L,n,k){const z=Array(n).fill(0);const f=i=>{if(i===L.length)return true;
 for(let j=0;j<n;j++){if(z[j]+L[i]>k||(j&&z[j]===z[j-1]))continue;z[j]+=L[i];
 if(f(i+1))return true;z[j]-=L[i];}return false};return f(0);}
const bad=[];
for(let d=33;d<=64;d++){
 const L=[5,4,3,2,1].filter(i=>((64-d)>>(i-1))&1);
 if(!fit(L,2,6))bad.push(d);
}
if(String(bad)!=="33,34,35,36")throw Error(bad);
```

## Why the archive matters

- [June labeled-subcube tomography](https://github.com/eliottcassidy2000/math/blob/85c54f4e1ad549ad00d2c779fb18c6154be78d42/01-canon/theorems/THM-2383-polarized-complete-subcube-gram-tomography.md): the coordinates of the cube matter. Here they give independent histogram factors; generic unmarked binary subspaces cannot silently replace the disjoint coordinate punctures.
- [October Paley linear-forest tensor engine](https://github.com/eliottcassidy2000/math/blob/2bf99b9fff7dd37bbafd6dcef24c517392eee091/04-computation/experiments/sierpinski_ocf_20261022/loop_engine_fast.py): contract labeled local response arrays rather than independently bounding the resulting scalar. The present contraction is a nonnegative zero-bin convolution, not the signed tournament cluster expansion.
- [November Chan–Pak ordinal parity compiler](https://github.com/eliottcassidy2000/math/blob/e088f2100beb9810010c7b3621b5f7d9d87b0419/05-knowledge/results/growing_deletion_lanes_20261117/ordinal.cpp): component data combine before a named target is tested. Here the target is the zero bin at an arbitrary prime; a binary parity compiler alone does not certify it.

These are simultaneous finite-prime hyperplane margins for a marked integral bank. They do not recover a common height, a Frobenius transport, or the original absolute-shtuka object.
