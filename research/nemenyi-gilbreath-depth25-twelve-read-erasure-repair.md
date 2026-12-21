# Twelve named cells repair one error and one erasure on the 128-state prime fibre

Starting from the [actual consecutive-prime depth-25 chord fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), there are 128 possible phase words, the full even-parity code on eight bits, repeated over 15 positions. All are attained with the same eight zero chords and initial phase. A named parity cell at a later depth is an independent report with its own possible report fault. Under one wrong report plus one announced erasure, **12 attempts suffice and are necessary**, even if an adaptive algorithm is allowed any binary question. An optimal fixed bank must use at least four later-row reports, and with one base report per phase there are just two possible sets of later check masks up to complementation.

## Fixed bank and optimal number of attempts

Read positions 0,…,7 at depth 25. Read four more cells (depth, zero-based position): (28,0), (28,2), (30,1), (31,0). Their parity masks on the eight phases are 15,60,102,85 in little-endian binary. This follows by taking the terms j with j a bitwise subset of the extra depth, then shifting by the cell position. The masks XOR to zero. The eight phases have eight distinct four-bit addresses, all even parity, so any two differ in at least two check positions. A nonzero difference of two candidate words already has at least two base positions. If it has exactly two, the additional check differences are at least two by the address property. If it has at least four, the base positions alone suffice. The transcript distance is four, allowing one erasure followed by one error.

For an adaptive lower bound, declare the first query erased. There are still 128 candidates with one adversarial wrong response possible. At depth q of the remaining decision tree there must be at least 128(q+1) distinct transcripts; padding to fixed depth preserves the counting bound. This is incompatible with 2^q at q=10, so at least 11 attempts remain, and 12 total are necessary.

## The later-row budget is sharp for fixed banks

Let p be the number of later probes in a fixed bank of 12, c_i the number of base reads of phase i, and l_i its p-bit later address (its column in the later projection). A two-phase flip gives the necessary inequality c_i+c_j+dist(l_i,l_j)≥4. Suppose p≤3. There cannot be two phases with c=0. If one phase has c=0, there is at least one singleton since at most 12 base reads are available. For p≤2 even that pair fails; for p=3 all singleton addresses must be the complement of the zero-read phase address, so there is at most one singleton. That takes at least 13 base reads. With no zero-read phase there are at least 4+p singletons, whose addresses must have pairwise distance at least two. For p≥1 the latter addresses have size at most 2^(p−1) by pairing along the first axis, and p=0 gives at most one. Thus p≤3 is impossible.

For comparison, for one error alone the [eleven-read address construction](https://github.com/eliottcassidy2000/math/blob/c64c8627208edc2d63227584abad0aafa8cf9ff6/research/hadamard-gilbreath-optimal-dyadic-phase-address-bank.md) needs exactly three later probes in any optimal fixed bank: with p≤2, no two phases can have zero base reads. If one is zero, there must be at least two singletons with at most 11 base reads, but each needs the unique complementary address at distance two. With no zero phase at least five singletons need distinct addresses and there are at most four. The [adaptive bisection](https://github.com/eliottcassidy2000/math/blob/62844aa164926c74edf8af094bda2dcea871a675/research/nemenyi-gilbreath-next-row-checks-sharp-phase-budget.md) reaches eleven with at most two later probes.

## Two check bases with eight base reports

With one base read per phase, the eight addresses must form an independent set of size eight in the four-cube. Every such set is a parity class: degree counting forces its complement also to be independent, and the cube is connected and bipartite. Hence each coordinate divides the phases 4:4. Pascal rows of extra depth 3,5,6 are the only higher depths with nonconstant masks of weight four (all extra depths ≥7 have zero parity on this fibre). Their shifts give seven masks up to adding the all-ones phase relation. Checking the 35 four-subsets leaves exactly two, both using extra depth 6. This classifies the systematic bank, not every possible successful fixed bank.

These statements decode parity only. They cannot recover exact integer heights or settle the leading wall.

```js
const pc=n=>{let k=0;while(n){n&=n-1;k++}return k};
const pool=[];
for(let r=1;r<7;r++)for(let x=0;x+r<15;x++){
 let m=0;for(let j=0;j<=r;j++)if((j&r)===j)m^=1<<((x+j)%8);
 if(pc(m)===4)pool.push(Math.min(m,255^m));
}
const M=[...new Set(pool)].sort((a,b)=>a-b), pass=[];
for(let s=0;s<1<<M.length;s++)if(pc(s)===4){
 const bank=M.filter((_,i)=>s>>i&1);
 let d=12;
 for(let w=1;w<256;w++)if(pc(w)%2===0)
  d=Math.min(d,pc(w)+bank.reduce((a,m)=>a+(pc(w&m)%2),0));
 if(d>=4)pass.push(bank);
}
const named=[[3,0],[3,2],[5,1],[6,0]];
const actual=named.map(([r,x])=>Array.from({length:r+1},(_,j)=>j)
 .filter(j=>(j&r)===j).reduce((m,j)=>m^(1<<((x+j)%8)),0));
if(actual.join()!=="15,60,102,85"||M.length!==7||pass.length!==2)throw Error("replay");
console.log(M,pass,actual);
```
