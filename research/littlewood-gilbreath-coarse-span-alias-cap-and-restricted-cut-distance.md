# At cap seven, the coarse span observer has a restricted cut space

Hardy's [zero-test all-cut atlas](https://github.com/eliottcassidy2000/math/blob/6c1e74e386fc99f10bac1548da57929f156bc25e/research/hardy-gilbreath-eight-gap-all-cut-zero-versus-positive-actual-primes.md) establishes the min-cut law for unrestricted exact interval reports on actual consecutive primes. **What if the reports themselves are coarse?** Keep ordered prime residues mod 12, trusted exact span, and positive integral half-gap cap H. The following sharp results separate the information in the coarse interval read from its exact counterpart.

## Exact small prime cutoff

For consecutive odd primes at L=2,3,4 gaps, H=7 suffices to determine the normalized apex from the residues and span alone. At H=8 the apex becomes ambiguous. For L=5,6,7,8, H=6 suffices, and H=7 is already ambiguous on actual primes. Thus the first ambiguous H is 8,8,8,7,7,7,7 across L=2,...,8. This is a statement about interior absolute-difference apices, not the leading wall.

Proof: residues give each half-gap mod6. At cap7 the only ambiguity is 1 versus 7, and span fixes the number of 7s. At L2, swapping two entries never changes the apex. For starts above 3, adjacent slots cannot both have half-gap 1 mod3: the three consecutive odd prime residues would cover all classes mod3. Consequently at L3 or4 at most two slots can be ambiguous; if there are two, a different consistent tape exchanges them.

For L3 the only possible exchange is between endpoints, a reversal. For L4 up to reversal there are two exchange shapes:
- positions 0,2: tapes (1,b,7,d) and (7,b,1,d). The mod3 prefix path forces b=2 or5 and d in {2,3,5,6}. For these eight pairs the absolute third differences agree (table automatically checked below).
- positions 0,3: tapes (1,b,c,7) and (7,b,c,1). The prefix path forces one of b,c in {2,5}, the other in {3,6}; in all eight cases the apices agree.

If a window begins at 3, its start residue 3 mod12 uniquely fixes that starting prime among primes. There is no alternative actual window. H≤6 always fixes every gap. The seven literal witness pairs below establish all sharp failures.

## General half-gap cap: the unrestricted threshold is different

For a modulus M≥6 on half-gaps and trusted span, every gap is determined if H≤M. At H=M+1 the full tape need not be determined. For L≥3 even the apex can change (for L=2 the first possible cap is M+2).

If L is not a power of two, take a constant-one tape with a single exceptional M+1, and move that exception from a position with odd binomial coefficient in row L−1 to a position with even coefficient. Lucas/Rule90 gives apices M and 0. If L=4 the two tapes with excess over one equal to M e_0+e_2 and M e_1+e_2 have apices M−1 and M−3. If L=4b with b≥2 a power of two, use excess M e_0+e_b and M e_1+e_b. Both have total excess M+1 and identical residues. The first apex is M−3 because the binary tail at column1 is one exactly three times before the wall ends, when the age is b−1 mod b. In the second tape, the binary tail at column2 fires in pairs of ages b−2,b−1 mod b. The column1 height B_t is M minus the cumulative count, hence B_(L−2)=M−6 and nonnegative throughout. The leftmost height at even times toggles bitwise on the even tail firings: A_(2j+2)=|A_(2j)−C_(2j)|, with A_0=0, C binary, because A_(2j+1)=|B_(2j)−A_(2j)| and B_(2j+1)=B_(2j)−C_(2j). The B=0 corner has C=0 and the same identity. Three even firings give A_(L−2)=1. The final apex is |M−7|, different from M−3 for M≥6. For L2 cap M+1, any unequal aliases are exchanged 1,M+1, so the apex agrees; at M+2 compare (1,M+2) and (M+1,2).

This is an exact arithmetic distinction: actual primes at L3 and4 buy one more cap unit than unrestricted tapes via mod3 forbidden adjacent transitions.

## Coarse modular read distance with a fixed number of high slots

At H=M+1, let K be the number of ambiguous slots with residue 1, and k the count of high values M+1 fixed by the trusted span. Other values are known. Mark compressed binary word b∈{0,1}^K of weight k. A paid interval reports its number of high values modulo any uniform q≥2. For reconstruction of the complete word (unrestricted constant-weight model), the exact report distance is

    min |δ_G(S)| over nontrivial endpoint-identified cuts S with ≤2 min(k,K−k) boundary transitions along the natural order.

Here G has a vertex at each compressed prefix position, endpoints 0,K identified, and separate physical reports may be parallel edges. An interval whose two compressed endpoints coincide is uninformative. If k=0 or K there is only one word and no adverse pair.

Proof: two words of the same weight differ in at most 2 min(k,K−k) slots. Their prefix difference modulo q is nonconstant (a changed slot increments ±1, nonzero mod q); taking a nonempty non-anchor residue class gives a cut with no more boundary changes than the word difference, and every cut edge has a differing report. Conversely any allowed binary cut has r positive and r negative unit-gradient transitions, r≤min(k,K−k). Put ones on the positive-gradient positions in one word, on the negatives in the other, and fill the same k−r ones among the K−2r remaining slots. This is possible precisely by the displayed bound. Reports differ exactly across the cut since their difference is 0 or ±1. Thus restricting the latent register to fixed-weight words can make the ordinary graph min-cut overly pessimistic. This proves a full-height distance formula, not an apex-only formula; actual prime restrictions can further remove witnesses.

For k=1 or K−1, clean reconstruction at unrestricted interval length needs exactly ceil(K/2) binary interval reads. Each of K cyclically adjacent possible exceptional-slot pairs must be separated, and each proper interval separates exactly two such pairs, so 2r≥K. The 2r distinct states of the sequence zero, successively add bits 1,...,r, then successively turn off bits 1,...,r−1, supply K states with each bit supported on one interval. This sharp one-mark decoder need not reconstruct arbitrary heights: K=4 with intervals (0,2),(1,3) distinguishes all four singletons despite a disconnected quotient graph. Higher fault distance d requires ≥ceil(Kd/2) by the same cyclic adjacency bill; sufficiency not claimed here.

## Literal replay
```js
const W=[{"L":2,"cap":8,"starts":[839,1931],"t":[[7,2],[1,8]],"apices":[5,7]},{"L":3,"cap":8,"starts":[107,1931],"t":[[1,2,7],[1,8,1]],"apices":[4,0]},{"L":4,"cap":8,"starts":[311,2111],"t":[[1,2,7,3],[1,8,1,3]],"apices":[3,5]},{"L":5,"cap":7,"starts":[101,857],"t":[[1,2,1,2,7],[1,2,7,2,1]],"apices":[4,0]},{"L":6,"cap":7,"starts":[97,853],"t":[[2,1,2,1,2,7],[2,1,2,7,2,1]],"apices":[4,0]},{"L":7,"cap":7,"starts":[100501,209533],"t":[[5,3,1,2,7,5,1],[5,3,7,2,1,5,1]],"apices":[2,0]},{"L":8,"cap":7,"starts":[1449557,3630953],"t":[[3,7,3,2,1,5,1,5],[3,1,3,2,1,5,7,5]],"apices":[3,1]}];
const apex=t=>{while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));return t[0]};
const prime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true};
for(let w of W){let P=w.t.map((g,b)=>{let a=[w.starts[b]];for(let x of g)a.push(a.at(-1)+2*x);
 for(let p=a[0];p<=a.at(-1);p++)if(prime(p)!==a.includes(p))throw Error("adjacency");return a});
 if(P[0].some((p,i)=>p%12!==P[1][i]%12)||P[0].at(-1)-P[0][0]!==P[1].at(-1)-P[1][0]||
 w.t.some((g,i)=>apex(g)!==w.apices[i])||w.apices[0]===w.apices[1])throw Error("marks");
}
for(let b of [2,5])for(let d of [2,3,5,6])if(apex([1,b,7,d])!==apex([7,b,1,d]))throw Error("02");
for(let b of [2,5])for(let c of [3,6])for(let [u,v] of [[b,c],[c,b]])
 if(apex([1,u,v,7])!==apex([7,u,v,1]))throw Error("03");
for(let L of [8,16,32,64,128])for(let M of [6,7,8,12,30,100]){
 let t=Array(L).fill(0);t[L/4]=1;let u=t.slice();t[0]=M;u[1]=M;
 if(apex(t)!==M-3||apex(u)!==Math.abs(M-7))throw Error("dyadic");
}
```

## Historical lenses

- [Zeckendorf twin-sandwich six-state carry board](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/weil-zeckendorf-twin-sandwich-six-state-carry-board.md): mod3 excludes neighboring named slots. Here the same finite-state exclusion removes otherwise legal exchanges at three and four gaps.
- [November square-sum edge birth and cycle freedom](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/05-knowledge/results/square_birth_windows_20261103/GROWTH.md): fixed degree counts conceal named changing parents. Here the fixed number of high gaps conceals their locations, but bounds the number of cut transitions.
- [Rule90 K4 Sierpiński overlap energy](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/rule90-k4-sierpinski-overlap-gram-sharp-energy.md): XOR merges occupancies but named pulse counts retain their intersection. Here the exact integer wall subtracts three or six marked visits from a large spike, rather than simply following the parity shadow.

Next: price restricted cyclic-run cuts at higher weight/fault levels, and determine prime-specific witnesses at cap7 and length 9+. No implication of Gilbreath convergence.
