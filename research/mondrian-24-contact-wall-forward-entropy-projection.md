# The sharp forward-entropy contact margin of the 24-tile Mondrian diagram

[Hardy's real-area chambers](https://github.com/eliottcassidy2000/math/blob/f6346d9b1df1dfdd16a77381fabce37c78b35ea6/research/mondrian-24-positive-area-contact-chambers.md) describe the five independent contact comparisons. Combine them with [Euler's finite entropy identity](https://github.com/eliottcassidy2000/math/blob/8b718b947c8e1621bec0de0dd96534289eea1c44/research/mondrian-finite-entropy-pythagoras.md) and the [bipolar contact gluing](https://github.com/eliottcassidy2000/math/blob/76b35c699018fb66a38fe9a083a55011923c55a/research/mondrian-plane-contact-dual-slice-and-log-pythagorean-stability.md). The distance to a contact wall in forward relative entropy is an exact one-axis optimization even though tile areas are bilinear.

Fix both terminals of the published rectangle and all of its labelled tile-to-coordinate incidences. Use probability tile areas \(p_i=w_i h_i/(WH)\) at the equal-area layout and \(p'_i=w'_i h'_i/(WH)\) at another positive realization. The cost is \(D(p\|p')=\sum_i p_i\log(p_i/p'_i)\), with natural logarithms.

**Result.** The nearest layout losing an original contact or crossing out of its chamber is on the single wall **x₂₀₄₈=x₂₆₈₈**, where the 4–15 contact vanishes. Its entropy cost lies strictly between **0.00203772 and 0.00203775**. All heights can stay fixed, and the minimizing positive width chart is unique. These are fixed-incidence guarantees; they do not allow a change of the incidence graphs themselves.

| Wall | Certified interval for the minimum |
|---|---:|
| x2048=x2688 | (0.00203772, 0.00203775) |
| x2688=x3456 | (0.00212708, 0.00212711) |
| x6888=x9408 | (0.01743841, 0.01743845) |
| y4818=y7890 | (0.02760027, 0.02760033) |
| y6930=y10450 | (0.04634418, 0.04634425) |

## Exact projection theorem

For the same fixed box and incidences, an arbitrary positive reference layout satisfies
$
D(p\|p')=
 D(p\|w'h/(WH)) + D(p\|wh'/(WH)).
$
Both cross packets have the same total by summation by parts; they are positive and realizable by the paired contact theorem. This is simply the exact splitting of the logarithm plus the requisite normalizations. Thus on a width wall, fix the original height: the other nonnegative term can then attain zero. Equality there forces that height, since positive reference widths recover the height differences and the height graph is connected. The same argument swaps the axes. More generally, any closed combination of inequalities specified separately on the two axes projects by minimizing independently on the two restricted potential cones; strict constraints may give only an infimum.

On one axis a wall identifies two incomparable coordinate vertices. Pin the two terminals at 0 and 1. The remaining objective is to maximize \(\sum_i p_i\log(w'_i)\), up to the harmless original scale factor. This is a strictly concave log barrier on the contracted directed graph: a nonzero potential variation changes an edge because the graph is connected and its terminals are pinned. A topological order proves feasibility; the interior optimum exists because the boundary loses an edge with positive weight. Applying the single-vertex contraction separately to all five walls gives the numbers in the table. A layout violating a strict chamber sign crosses at least one of these walls along the line segment of potentials from the reference. The entropy is convex along that segment (each term is minus the log of a positive affine edge difference). Consequently a chamber violation cannot cost less than the cheapest wall. At the displayed nearest-wall optimizer the other inequalities are strict; this follows also from the strict ordering of the other four certified wall minima, together with convexity along the segment. With the original heights fixed, the known witness contact on this wall has zero overlap, so the lower bound is attained.

## Rational certificates, not a floating-point choice

For each wall use one candidate on a billion-point normalized coordinate grid and identify the two variables before taking the gradient. At a feasible candidate (x), concavity gives an upper bound for the optimal unnormalized log objective \(L^*\le L(x)+\|\nabla L(x)\|_1\), since each free variable of any candidate lies in [0,1]. For equal areas take the sum \(L=\sum_i\log(w_i')\) and divide by 24 at the end. Thus a bounded gradient supplies a rigorous **lower** bound on the minimum cost, while evaluation at the candidate gives the upper bound. The replay uses log series \(\log(a/b)=2\sum_{k\ge0}z^{2k+1}/(2k+1)\), (z=(a-b)/(a+b)). All its ratios satisfy \(|z|\le1/2\), so after 40 terms the omitted tail is below (10^{-18}). It uses integer divisions at scale (10^{18}), charges one unit for each term's truncation, and bounds all gradient truncations by 48 units across 24 edges. All approximate grid values are evidence only through these inequalities.

```js
const E={"V":[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]],"H":[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]]};
const data=[{"p":2048,"q":2688,"L":16128,"labels":[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128],"xx":[0,47885918,143657754,143657754,228633032,324128249,320817813,435336259,434951604,577974507,685566706,784475293,904455691,1000000000]},{"p":2688,"q":3456,"L":16128,"labels":[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128],"xx":[0,47323166,117330824,193369372,193369372,295475649,348589912,414888331,455988069,589804001,689849665,785928977,904527004,1000000000]},{"p":6888,"q":9408,"L":16128,"labels":[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128],"xx":[0,48500219,140310505,151312783,243097945,362037383,295723557,508233001,392752269,508233001,672888237,782904890,905997500,1000000000]},{"p":4818,"q":7890,"L":13200,"labels":[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200],"xx":[0,47452651,99771292,158839073,251288469,436187260,557658746,436187260,649866614,759293225,882495496,920846208,1000000000]},{"p":6930,"q":10450,"L":13200,"labels":[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200],"xx":[0,47062386,98403170,155448487,237330965,362157649,611811016,475340219,690753114,611811016,895161512,910935801,1000000000]}];
function cert(E,{p,q,L,labels,xx}){
const Q=10n**18n,S=10n**9n,M=40n, x=new Map(labels.map((l,i)=>[l,BigInt(xx[i])])), g=new Map(), norm=l=>l===q?p:l;
let near=0n, err=0n;
for(const [u,v] of E){
 const w=x.get(v)-x.get(u);if(w<=0n)throw "nonpositive";
 const a=BigInt(v-u)*S,b=BigInt(L)*w, den=a+b, raw=a-b, n=raw<0n?-raw:raw;
 if(2n*n>den)throw "series range";
 let z=0n,np=n,dp=den;
 for(let k=0n;k<M;k++){z+=(2n*Q*np)/((2n*k+1n)*dp);np*=n*n;dp*=den*den;}
 near+=raw<0n?-z:z;err+=M+1n;
 for(let [l,s] of [[u,-1n],[v,1n]]){l=norm(l);if(l!==0&&l!==L)g.set(l,(g.get(l)||0n)+s*((Q*S)/w));}
}
let excess=48n;for(let x of g.values())excess+=x<0n?-x:x;
const low=near-err-excess, high=near+err;
return [Number(low)/Number(24n*Q),Number(high)/Number(24n*Q)];
}
for(const d of data)console.log(d.p,d.q,cert(d.L===16128?E.V:E.H,d));
```

For transfer, the [common-forest read certificates](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) price the common label set for two clean observations, while the same two axes here decouple exactly in a particular Bregman divergence. The reverse relative entropy need not project the same way: changing the first argument makes its weights depend on both proposed axes.
