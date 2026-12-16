# Equal-ratio 3617: the six-spaced repair costs exactly 2k+1 through 75 deletions

Use the fixed equal-ratio width-eight stencil and prefix of the [one-to-three deletion census](https://github.com/eliottcassidy2000/math/blob/41e3ca8907883fb9d4597d5311cad5e973e4738f/research/gilbreath-3617-exact-one-two-three-deletion-repairs.md). Delete exactly the reference tiles at R={6,12,…,6k}, with 1≤k≤75. The minimum number of *foreign* tiles needed is **2k+1**. This is a prescribed deletion family, not minimization over every size-k deletion set.

Write a foreign tile as (type i, lane-0 coordinate x), so its lane-j address is x+Sᵢⱼ mod 452. All within-R differences are sixfold and lie between −444 and 444 as ordinary integers. The reference prefix does not cover any lane-0, 1, 3 or 5 requirement on R. In lane 7 it covers only the first site.

* Lower bound 2k: no foreign type hits both a lane-0 requirement and a lane-3 requirement. Thus at cost 2k each tile is tied to exactly one of those 2k required sites, one tile to each.
* No lane-3 tile can also hit a lane-5 requirement. To hit all k lane-5 requirements, the k lane-0 tiles must therefore give a permutation of R in lane 5, with either step −6 (type 5) or +198 (type 6). At least one type 6 must occur, since −6 alone misses the last site. If it occurs at x, then x+198∈R in ordinary coordinates and x is not the last site.
* No lane-0 tile reaches a lane-7 requirement. The only lane-3-to-7 contact is type 1 and goes forward six. Consequently the first k−1 lane-3 tiles must be type 1. Type 1 in lane 3 cannot reach a lane-1 requirement; the final lane-3 tile can only reach its own lane-1 site, since the only admissible differences are zero and +6.
* The lane-1 requirement at x where type 6 was used is now uncovered. Among the two allowed lane-0 types only type 5 can hit lane 1 at a site in R, and it can do so only at its own site. This contradicts a 2k-tile repair. In particular the apparent 34-site lane-5 resonances do not remove the endpoint cost: the extra lane-1 read detects them.

For the upper bound place type 5 at x and type 1 at x+9 for each x∈R, then use type 6 at 6k−198 mod 452. The type-5 tiles give lanes 0,1,2,4 and the backward lane-5 chain; the type-1 tiles give lanes 2,3,4,6 and the forward lane-7 chain. The final type-6 tile supplies the last lane-5 site. Prefix supplies the first lane-7 site. At k=76 the ordinary span reaches 450, creating more cyclic contacts, so the same lower bound need not apply.

This is a lane-packing certificate for a fixed synthetic wheel. It does not reopen or replace the [full equal-ratio uniqueness proof](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md), and does not establish any result about actual consecutive prime gaps. The archive move is the [Pascal-slope distinction between fixed steps and an unmarked recurrence](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-pascal-slope-d-family-and-its-pisot-towers.md): the two move sizes are not sufficient, since the same physical tile must meet additional lane obligations.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N, S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
const chart=(j,l)=>S.flatMap((s,i)=>Array.from({length:149},(_,x)=>6*(x-74)).filter(d=>mod(d)===mod(s[j]-s[l])).map(d=>[i,d]));
for(const [j,l,w] of [[3,0,[]],[5,0,[[5,-6],[6,198]]],[5,3,[]],[7,0,[]],[7,3,[[1,6]]],[1,0,[[2,198],[5,0]]],[1,3,[[0,0],[3,6],[4,0],[6,0]]]]) {
 if(JSON.stringify(chart(j,l))!==JSON.stringify(w))throw Error(JSON.stringify([j,l,chart(j,l),w]));
}
for(let k=1;k<=75;k++){
 const R=Array.from({length:k},(_,i)=>6*(i+1)), wanted=R.flatMap(x=>F.flatMap((f,j)=>f.includes(x)?[]:[j*N+x]));
 const B=R.flatMap(x=>[[5,x],[1,mod(x+9)]]);B.push([6,mod(6*k-S[6][5])]);
 const hit=new Set(B.flatMap(([i,x])=>S[i].map((s,j)=>j*N+mod(x+s))));
 if(B.length!==2*k+1||new Set(B.map(([i,x])=>i*N+x)).size!==B.length||wanted.some(z=>!hit.has(z)))throw Error(k);
}
```
