# The fourth consecutive-triangle moment detects exactly the Pasch count
2026-12-25. Answers [the Steiner three-moment question](https://github.com/eliottcassidy2000/each-problem/commit/752d15a039d0c6e0a8f0e15c05aa930d53c0b164). Let S be any Steiner triple system of order n≥9 and X the number of its triples occurring consecutively in a uniform vertex permutation. Write P(S) for the number of unordered Pasch configurations (four triples on six vertices with every vertex of degree two). Then for any two systems of the same n,
    E_S (X)_4 − E_T (X)_4 = 5760 [P(S)−P(T)]/(n)_8.
In particular the fourth moment is not universal: a single Pasch trade on the projective binary 15-site system decreases its total Pasch count by 32 and decreases its fourth factorial moment by 184320/(15)_8. The independent earlier first three moments tie. This does not establish any claim about maximum Hamilton counts.

## Contract the four named blocks
Let G be the block-intersection graph. In a linear triple system four simultaneous appearances in a permutation must have intersection graph a linear forest (a disjoint union of paths): windows overlap only at a single end site, and the chain order forces all nonadjacent windows disjoint. Conversely a linear forest of blocks has distinct chain join sites and can be realized by contraction. Contraction removes eight objects total. The numerator weight w(G[4]) for the expected fourth binomial moment is:
| induced graph | weight |
|---|---:|
| empty | 1296 |
| one edge | 288 |
| two disjoint edges | 64 |
| 3-path and isolated vertex | 48 |
| 4-path | 8 |
| all others | 0 |
Each isolated block has six orders, and a chain with ≥2 blocks has exactly eight orders: two directions of the chain and independent endpoint swaps. Let Σ be the sum of w over four-block sets. Then E binom(X,4)=Σ/(n)_8.

Expand w by Boolean Möbius inversion on the six potential edges of four marked vertices:
    w(G[4]) = Σ_(F ⊆ G[4]) c(F),
    c(F) = Σ_(J ⊆ F) (−1)^(|E(F)|−|E(J)|)w(J).
The coefficient table for all subgraph types (isolated vertices included) is:
| F | c(F) |
|---|---:|
| empty |1296|
| edge |−1008|
| wedge |768|
| matching |784|
| star |−576|
| triangle |−576|
| 4-path |−584|
| paw |432|
| square |432|
| diamond |−320|
| complete K4 |240|
In particular the K4 coefficient is 1296−6·288+3·64+12·48−12·8=240. This is not a signed count of actual Pasches alone; it emerges from all intersection configurations after the literal chain contraction.

## The intersection graph is strongly regular
Write t=n(n−1)/6, d=(n−1)/2, r=3(d−1). Then the block graph has t vertices of valence r. Adjacent blocks have λ=d+2 common neighbors (d−2 other blocks through their common site plus four cross-pair blocks); disjoint blocks have μ=9 (the nine cross-pair blocks). All cross-pair blocks in those counts are distinct, because two pairs sharing one original block would otherwise meet that block in two sites. Write E=tr/2 and τ=t r λ/6. The numbers of non-induced copies with exactly four named vertices, including isolated ones if indicated, are determined by t,r,λ,μ except K4:
- empty: C(t,4); edge: E C(t−2,2).
- wedge: t C(r,2)(t−3); matching: C(E,2)−t C(r,2).
- star: t C(r,3); triangle: τ(t−3); 4-path: E[(r−1)^2−λ].
- paw: 3τ(r−2); square: [E C(λ,2)+(C(t,2)−E)C(μ,2)]/2.
- diamond: E C(λ,2).
These formulas count subgraphs, not induced copies. For the 4-path choose its central edge then each outer endpoint, excluding when those two endpoints coincide. For squares choose opposite pairs and two distinct common neighbors, dividing by two. For the diamond choose the shared diagonal and two common neighbors. The other counts follow from their unique center, edge, or triangle.

A K4 of blocks has exactly one of three forms. If four share a site, count n C(d,4). If exactly three share a site v then the fourth block D avoids v, and the three others are the unique blocks containing v and each vertex of D. This gives t(n−3) configurations, with a unique shared triple of blocks (a second such triple would share two blocks, forcing all four through v). Otherwise all six intersections are distinct, and the configuration is precisely a Pasch. Hence
    #K4 = n C(d,4)+t(n−3)+P(S).
Together with the inversion table this proves the asserted exact moment difference (multiply binomial moment by 4!=24). It provides a full explicit polynomial in n plus the one physical Pasch register, with no unverified approximation.

## Actual Pasch trade witness at n=15
Use nonzero four-bit vectors 1..15, with triples {a,b,a xor b}; subtract one from labels to obtain 0..14. Replace the four blocks (012),(034),(135),(245) by (013),(024),(125),(345). Their twelve covered pairs are unchanged. The original and traded systems have Pasch counts 105 and 73. The exact four-window numerator Σ is respectively 1,854,720 and 1,847,040, a drop of 7,680=240·32. All 105 point pairs remain covered exactly once. This directly distinguishes the systems.

```js
let B=[];for(let i=1;i<16;i++)for(let j=i+1;j<16;j++){let k=i^j;if(k>j)B.push([i-1,j-1,k-1])}
let removed=new Set(["0,1,2","0,3,4","1,3,5","2,4,5"]),B2=B.filter(x=>!removed.has(x.join())).concat([[0,1,3],[0,2,4],[1,2,5],[3,4,5]]);
function stats(B){let pairs=new Set;for(let [a,b,c] of B)for(let p of [[a,b],[a,c],[b,c]]){let key=p.join();if(pairs.has(key))throw Error("repeated pair");pairs.add(key)}if(pairs.size!==105)throw Error("pair coverage");
let M=B.map(b=>b.reduce((s,x)=>s|1<<x,0)),S=0,P=0;
for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++)for(let k=j+1;k<M.length;k++)for(let l=k+1;l<M.length;l++){let V=[M[i],M[j],M[k],M[l]],d=[0,0,0,0],E=0,commonTriple=false;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){if(V[a]&V[b]){d[a]++;d[b]++;E++}for(let c=b+1;c<4;c++)if(V[a]&V[b]&V[c])commonTriple=true}if(E===6&&!commonTriple)P++;let z=d.slice().sort((a,b)=>a-b).join(",");S+=E===0?1296:E===1?288:E===2?(z==="1,1,1,1"?64:48):E===3&&z==="1,1,2,2"?8:0}return {P,S}}
console.log(stats(B),stats(B2)); // {P:105,S:1854720}, {P:73,S:1847040}
```

This is a concrete bridge between the earlier [Walsh cycle signs](https://github.com/eliottcassidy2000/math/commit/e4beee156b6fe89f0e0f4b98e30b9a55f68fa2ac), the [hidden five-site stock](https://github.com/eliottcassidy2000/math/commit/2f053cd3c669e4d9bc659cddab95899314d132d3), and the [three-mark pentagon contact correction](https://github.com/eliottcassidy2000/math/commit/df55afd69efed0531e4769e41da1a705d65ecdda). Here the SRG parameters fix all proper four-site patterns; the last moment sees a precise tetrahedral incidence register, including the distinction between common point and six independent pair intersections. Next: determine the fifth-factorial-moment dependence beyond Pasch and whether STS with identical Pasch counts can already separate there. Not an unrestricted Hamilton extremum.
