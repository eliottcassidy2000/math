# Period-six phase-reset optimum: 38

In the [depth-ten packing model](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md), restrict to a tape of physical period six with one passing start in every period. The [standalone seam](https://github.com/eliottcassidy2000/math/blob/2457aa950e0aadd5e11291e6d593cc4c6379310c/research/riemann-gilbreath-two-depth-ten-windows-exact-phase-reset-budget.md) needs at least 34 prime-phase resets; the first periodic witness used 48. **The exact period-six minimum is 38.** The same 28 capacity obstructions hold. Six more primes are individually impossible on this period (347,431,467,571,599,677), and four joint resets are necessary beyond those 34. The seven possible extra quadruples and representatives are:

```
421,463,541,617: 29,39,17,31,77,75
463,541,613,617: 29,39,17,31,77,99
421,463,541,751: 29,39,14,32,87,75
463,541,593,751: 17,45,15,32,75,99
463,541,691,751: 29,39,14,32,87,99
463,541,751,797: 29,39,14,32,75,99
479,541,593,751: 17,9,87,104,3,63
```

In particular 541 is a reset at every periodic optimum here. Each tape and reset list was independently checked by raw endpoint residues. This does not count the number of physical tapes realizing a quadruple.

## Even without periodicity, two adjacent seams cannot both attain the standalone minimum

On a common tape with passing starts 0,6,12, the two consecutive seams cannot both cost 34. Thus the asymptotic mean cost of a chain with gap six is at least 34.5, and the period-six construction shows it is at most 38. We do not claim 38 is optimal in the unrestricted chain.

## Replay

Use `prepare,witness` as in the linked standalone seam test. For period six compress a phase box of length 10 (local test) or 16 (common phase) by identifying j with j mod 6, intersecting every domain mask assigned to each shared physical block. A single local bank at position zero then represents all windows. Run the same singleton and residual optimal reset searches from the standalone test on these folded banks. There were 149 visited removal sets. For clarity, the folded box can be built with the following code; its inputs use the same 15-bit packing per return:
```js
const b10=prepare(blocks,10),b16=prepare(blocks,16);
const U=Array.from({length:6},(_,i)=>(b10.whole&32767n)<<BigInt(15*i)).reduce((a,b)=>a|b);
const A=Array.from({length:30},(_,i)=>1n<<BigInt(3*i)).reduce((a,b)=>a|b);
const nz=x=>((x|(x>>1n)|(x>>2n))&A)===A;
const fold=(h,n)=>{
 let x=U;
 for(let j=0;j<n;j++){
   const k=BigInt(15*(j%6));
   x&=((h>>BigInt(15*j)&32767n)<<k)|~(32767n<<k);
 }
 return x;
};
const project=(B,n)=>B.map(([p,H])=>[p,[...new Set(H.map(h=>fold(h,n)).filter(nz))]]);
const local=project(b10.banks,10), common=project(b16.banks,16);
```
For the adjacent-seams exclusion, start from the physical local-bank system at 0,6,12. Try all ordered pairs of the six optimal standalone reset triples. For each, append the sixteen-return common-phase banks at starts 0 and 6, each omitting its named reset triple and the three individually forced omissions 431,571,599; the 28 capacity-forced primes have no boxes in the depth-16 bank. Put unconstrained masks outside each bank's physical range. All 36 cases are inconsistent (at most 30 witness calls each). The separation argument then pairs consecutive seams, each pair costing at least 69. These are modular compatibility costs, not bounds for prime runs.
