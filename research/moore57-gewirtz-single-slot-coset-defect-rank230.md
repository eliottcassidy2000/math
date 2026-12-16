# The rational double-Gewirtz reshuffle rank is at least 230

**Conditional on both marked Gewirtz ends.** This improves the [even-multiplicity bound of 229](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md). It does not address Moore completions without these marks or decide existence.

For a doubled residual strip, keep the full 54-slot stabilizer kernel D and its weights w in {0,1,2}. Write d for the number of opposite pairs and h=28−d, so there are exactly 2h singleton weights. Relative to the squared-Gram-row bound 19936+180d, the three guaranteed defects for h=0,1,2 are 144,94,44. In particular the defect is at least 144−50h for all h (for h≥3 this is nonpositive).

## Split support does not get a discount

Every cross-half entry of D is 2 (checked on the marked permutations below). In either sign half the within-half bound for mass b is 90||w||²+(198/72)b². Keeping both masses b1,b2 therefore loses (3/2)b1b2 against the unqualified row bound, plus the nonnegative within-half deficits. If each mass is at least 2, this loses at least 162. If the smaller mass is 1, its diagonal kernel entry is 54, so its own deficit is 90+198/72−54=155/4. The total defect is at least (3/2)55+155/4=485/4. For h=0 the mass-one case cannot occur.

## One-half support with two or four singleton weights

Use the eight nine-slot cosets, quotient C and K(4,4) of [the 229 proof](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md). For coset masses m_i of sum 56, the exact quotient contribution is
`8624 + 10 sum(m_i²) − mᵀ C m/9`, at least `2 sum(m_i−7)²`. For an edge with m_i ≠ m_j mod 3, the three integer triple-mass differences cannot all agree. Their centered squared norm is at least 2/3, so the edge contributes at least 8. If neither coset has singleton weights all three differences are even, raising that to 32. No charge is needed on the other edges.

For h=1 either the two odd-mass cosets hold one singleton apiece or both singletons are in one even-mass coset. Relax the latter case by trying each coset as their home. For h=2 relax all edges to the 8-unit charge and use only the cap of four on odd masses. Enumerate m_i from 0 through 18, pruning whenever twice the partial squared deviation already reaches the target defect. At h=1 the 288,806 terminal vectors that survive pruning have relaxed defect at least 140. At h=2 the 57,834 surviving vectors have relaxed defect at least 80. This certifies the advertised 94 and 44 without any realizability assumption about the individual triple differences. The h=0 case was proved in the preceding note.

## The joint two-axis bound

If u≥v are the doubled row and column fractions, the mean of h over *all* residual rows is 28(1−v). This bounds from above the contribution from doubled rows alone. Consequently the average squared Gram row is at most
```
23284 − 3348u + 5040v − max(0,144u − 1400(1−v)).
```
For fixed u this increases in v; set v=u. Both resulting slopes are positive (1692 and 148), so the maximum is at u=v=1 and is 24832. As in the preceding proof, remove the constant eigenvalue and use centered Cauchy–Schwarz. With n=56(55−m) this gives m+1+ceil((56n−3136)²/(24832n−3136²)). The minimum is **230** for m≤36 and **239** for m≤34. The earlier exclusion of m=35 means ranks 230–238 still force m=36.

## Cross-thread transfers

- [Gilbreath's full Boolean kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/3ff26c7ab4497534611b4d0acee9268a66be9aae/abstract-concepts/gilbreath-mod-thirty-two-exact-boolean-kernel.md): classify the allowed parity masks before optimizing. Here two singleton weights occupy at most two specified cosets, not an arbitrary real perturbation.
- [Octavic cross-pair veto](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6916271fbf0949111bb62cf7d7568f86ebaec9fe/sources/octavic-even-return-cross-pair-fourth-power-veto.md): check what couples the two halves. Here the cross block is exactly constant, so a concentrated singleton cannot export its within-half loss.
- [Half-guard reversal boundary law](https://github.com/eliottcassidy2000/abstract-structures/blob/d79a8fd2dadec3bfb3e91645b38fe23eb01bc03d/abstract-concepts/gilbreath-half-guard-reversal-boundary-law.md): charge a marked boundary change separately from the bulk. Here the exceptional pair costs only at touched triple partitions, instead of discarding all coset charges. None of these transfers imports a prime-gap or local-field claim into Moore-57.

## Reproduction

Run the JavaScript from the rank-229 note through the quotient-spectrum test (stop before `function lower`), then append:

```js
const H=K.map((_,i)=>i).filter(i=>!S.has(i));
if([...S].some(i=>H.some(j=>D[i][j]!==2n)))throw Error('cross constant');
const edges=graph.flatMap((a,i)=>a.filter(j=>j>i).map(j=>[i,j]));
for(const [allowed,cutoff] of [[2,94],[4,44]]) {
 let leaves=0, min=Infinity;
 const m=[];
 function visit(i,s,b,mask){
  if(b>=cutoff)return;
  if(i===8){
   if(s!==56)return;
   leaves++;
   let q=8624+10*m.reduce((a,x)=>a+x*x,0);
   for(let j=0;j<8;j++)for(let k=0;k<8;k++)q-=m[j]*Number(C[j][k]/9n)*m[k];
   // Relax each edge touched by a coset that might contain a single slot.
   // For four singles simply relax all edges; for two singles the odd
   // coset mask suffices unless both are in the same coset.
   function cost(t){
    return q+edges.reduce((a,[j,k])=>a+((m[j]-m[k])%3 ?
      ((t&(1<<j|1<<k))?8:32):0),0);
   }
   const z=allowed===4?cost(255):mask?cost(mask):Math.min(...m.map((_,j)=>cost(1<<j)));
   min=Math.min(min,z);
   if(z<cutoff)throw Error('counterexample '+m+' '+z);
   return;
  }
  for(let x=0;x<=Math.min(18,56-s);x++){
   const y=(x%2)?mask|(1<<i):mask;
   if(y.toString(2).replace(/0/g,'').length>allowed)continue;
   m.push(x);visit(i+1,s+x,b+2*(x-7)**2,y);m.pop();
  }
 }
 visit(0,0,0,0);text({allowed,cutoff,leaves,min});
}
function lower(m){
 const n=56n*BigInt(55-m),x=(56n*n-3136n)**2n,y=24832n*n-3136n**2n;
 return m+1+Number((x+y-1n)/y);
}
text([Math.min(...id.slice(0,37).map(lower)),Math.min(...id.slice(0,35).map(lower))]);
```
