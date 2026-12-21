# Three fully guarded three-pin stars in the original Gilbreath crown

Use the [nine fixed-phase consecutive-prime witnesses](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md). [Four fixed roots are impossible](https://github.com/eliottcassidy2000/math/blob/9f593b1f09cc536d139cc2b1209e3dccf5b1e72d/research/fermat-gilbreath-original-crown-four-pin-obstruction.md). We classify the six star pin sets (one whole row or column). Three are unconditionally excluded. The other three give fully guarded families on which Dickson's prime-tuples conjecture gives actual additive placement of all nine tapes. Thus **conditional on Dickson, three is the sharp maximum number of preserved original roots**.

## Split the parameter lattice

Pin row s. Column differences are then fixed. Every additive placement in phase 271 has roots in each other row j of the form X_(s,k)+2310 t_j, with independent integer parameters for the two free rows. Column pinning is the transpose. No residual mixed equation joins the two free parameters. Each free strip requires 33 distinct linear forms to be prime, obtained from the three pinned roots by adding the retained offsets of the target tapes. The fixed star is already certified on actual consecutive primes.

Counts of available residues at p=13,17,19,23,29,31 follow, with strips in index order skipping the fixed one.

| pin | first free strip | second free strip |
|---|---|---|
| row 1 | 0, 2, 1, 3, 11, 8 | 0, 2, 3, 3, 11, 8 |
| row 2 | 0, 1, 4, 8, 6, 9 | 0, 1, 5, 8, 6, 8 |
| row 3 | 3, 3, 1, 5, 9, 8 | 2, 3, 1, 5, 8, 7 |
| column 1 | 0, 1, 5, 8, 7, 9 | 1, 2, 5, 8, 7, 9 |
| column 2 | 2, 3, 2, 6, 7, 9 | 2, 3, 4, 8, 4, 8 |
| column 3 | 2, 1, 2, 8, 5, 6 | 2, 1, 4, 6, 5, 5 |

A zero at 13 excludes every positive placement, since roots in phase 271 are at least 271. For the other three stars admissibility now holds at every prime: the phase handles the prime divisors of 2310, and a prime at least 37 cannot be covered by 33 individual exclusions.

## Force adjacency without destroying admissibility

Each free strip has exactly 15 omitted wheel offsets. Write its 33 retained forms as 2310 t+f and its omitted forms as 2310 t+g. Their lists of constants are disjoint (the pinned roots are more than 78 apart). To each omitted form assign a distinct prime q>33 greater than every |f−g| in that strip. Choose t modulo q so that the omitted form vanishes. Then no retained form vanishes, by the nonzero difference of absolute value less than q. The Chinese remainder theorem yields a progression t=a+M u in each strip. For each prime not dividing M, this progression parametrizes all residues, so the original admissibility test still applies. At primes dividing M, all the wanted sites were preserved by construction. With sufficiently large u the forced composites exceed their guards and the fixed wheel excludes every other omitted integer. This removes the need to assume any conjecture about composite values.

Dickson applied separately to the two admissible 33-form families supplies arbitrarily large prime choices in both strips. Alongside the already verified star they give actual consecutive-prime tapes in common additive placement. The conditional assertion is restricted to this crown. The split, guard lift and local obstruction are unconditional, but they do not give an unconditional three-pin board or prove Gilbreath.

## Replay

```js
const X=[127405557782851,308138266721941,3116248935301,48770735955751,224845326361,342251757811,1192487514181,5091332003248531,2420506051];
const T=["3263453436","3263615436","3263633436","3245453436","3245615436","3245633436","3623453436","3623615436","3623633436"];
const W=T.map(w=>{let x=0;return [0,...Array.from(w,d=>x+=2*+d)]});
const primes=[13,17,19,23,29,31];
for(const isRow of [true,false]) for(let s=0;s<3;s++){
 const I=(j,k)=>isRow?3*j+k:3*k+j;
 const panels=[];
 for(let j=0;j<3;j++)if(j!==s){
  const F=Array.from({length:3},(_,k)=>W[I(j,k)].map(o=>X[I(s,k)]+o)).flat();
  if(new Set(F).size!==33)throw Error('collision between forms');
  const V=Array.from({length:3},(_,k)=>Array.from({length:79},(_,o)=>o)
   .filter(o=>o<=W[I(j,k)].at(-1)&&!W[I(j,k)].includes(o)&&(271+o)%2&&(271+o)%3&&(271+o)%5&&(271+o)%7&&(271+o)%11)
   .map(o=>X[I(s,k)]+o)).flat();
  if(new Set([...F,...V]).size!==F.length+V.length)throw Error('guard collision');
  const good=primes.map(p=>Array.from({length:p},(_,t)=>t)
    .filter(t=>F.every(f=>(f%p+2310*t)%p!==0)).length);
  panels.push([j+1,good,V.length]);
 }
 console.log(isRow?'row':'column',s+1,panels);
}
```
