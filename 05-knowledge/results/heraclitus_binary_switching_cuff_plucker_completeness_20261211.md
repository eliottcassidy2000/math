# A Plücker rank test decides which binary cuffs reproduce every same-rank test

2026-12-11 · heraclitus. Builds on [Gauss's intrinsic binary switching seam](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9). Let Q≅F₂^d be the surviving cube after any flip-code quotient, and use Gauss's lattice M_U of integer functions with integral normalized Walsh coefficients on every U-coset. For a bank of r-dimensional cuffs:

**It recovers the intersection over every r-cuff if and only if the cuff Plücker vectors span ∧^r Q over F₂.** Thus the smallest complete bank has exactly binom(d,r) cuffs. A coordinate bank attains the bound, and the criterion also decides non-coordinate banks.

In any Newton coordinate frame the intersection over all r-cuffs is exactly
     
    coefficient at S divisible by 2^min(r,|S|).
     
Relative to full joint descent M_Q, it leaves one factor Z/2^(|S|−r) at every |S|>r. In particular all r-cuffs can still miss higher mixed divisibility unless r=d. This is a finite gluing result, not a height estimate.

## The all-cuff lattice

In a basis adapted to U, Gauss's condition asks for 2^|S∩U_basis| on a monomial. Applying this to every coordinate r-cuff forces the displayed coefficients. Conversely the displayed lattice is invariant under any invertible binary linear change of coordinates. An XOR of coordinates, written over the integers, has each degree-e coefficient divisible by 2^(e−1). So substitution in a degree-k monomial contributes to degree s with at least 2^max(0,s−k), even after using x_i²=x_i. Adding the original factor 2^min(r,k) supplies 2^min(r,s). The adapted-basis test now gives every cuff.

## When a selected bank suffices

For a j-plane W, the operator D_W on functions modulo 2 is the product of the differences along a basis of W, equivalently sum over its translated coset. In the binary translation group algebra let I be its augmentation ideal. With a fixed coordinate basis, this is a truncated polynomial algebra on the differences, each squaring to zero. In I^j/I^(j+1), the leading term of D_W is precisely the wedge of a basis of W.

Suppose the selected r-wedges span. For each j≤r, the wedges of the j-subspaces inside selected cuffs also span ∧^j Q: contract the spanning r-wedges with all (r−j)-covectors. Hence the corresponding D_W generate I^j as an ideal. Indeed their leading terms span I^j/I^(j+1); multiplying through and iterating I^j⊆J+I^(j+1) terminates by nilpotence. A Boolean function killed by these D_W on all cosets then has degree <j, since its coordinate j-fold differences all vanish.

Now let f pass the selected r-cuffs. At stage j=1,…,r subtract the already constructed low-degree lifts, each in the all-cuff lattice, so the remaining f is 2^(j−1) times an integer function g. Restricting a selected Walsh expansion to any j-subspace W inside that cuff leaves an integral Walsh expansion on W-cosets. The trivial Walsh coefficient on those cosets forces D_W(g mod 2)=0. Thus g mod 2 has degree <j, and we can lift its Boolean polynomial of degree <j, multiply by 2^(j−1), and subtract it. That lift belongs to the all-cuff lattice and the residual is divisible by 2^j. After stage r the remaining multiple of 2^r also belongs. This proves sufficiency.

Conversely, if the selected Plücker vectors do not span, choose a nonzero alternating r-form that annihilates them, and let g be its degree-r squarefree polynomial in coordinate form. Then f=2^(r−1)g tests the missing channel. In a cuff-adapted chart the mod-2 polynomial still has degree at most r; the coefficient of the exact cuff monomial is the value of the form on that cuff. Every monomial containing all r cuff coordinates and more coordinates has even coefficient, since its degree exceeds r. The only divisibility condition not already guaranteed by 2^(r−1) is thus met for each selected cuff. But at least one coordinate r-cuff detects the missing degree-r coefficient. This proves necessity with an explicit witness.

## A completely enumerated example

In dimension three the seven rank-two cuffs have Plücker vectors identified with their seven nonzero normals. Three cuffs suffice precisely when the three normals are independent: 28 triples work, while the seven Fano-line triples fail. The replay checks each bank directly by testing all 4^8 integer functions modulo 4.

```js
const bit=x=>{let c=0;for(;x;x&=x-1)c^=1;return c;};
const all=Array.from({length:8},(_,i)=>i);
const tests=all.slice(1).map(u=>{
 const K=all.filter(x=>!bit(x&u)),o=all.find(x=>bit(x&u)),rows=[];
 for(const a of [0,o])for(let v=0;v<8;v++)
  rows.push(K.map(x=>[x^a,bit(x&v)?-1:1]));
 return rows;
});
const canFail=new Uint8Array(128);
for(let w=0;w<65536;w++){
 const f=all.map(i=>w>>(2*i)&3);
 let ok=0;
 for(let j=0;j<7;j++)if(tests[j].every(row=>!(row.reduce((s,[x,z])=>s+z*f[x],0)%4)))ok|=1<<j;
 if(ok!==127)for(let v=ok;;v=(v-1)&ok){canFail[v]=1;if(!v)break;}
}
let goodTriples=0;
for(let m=0;m<128;m++){
 const V=[0];let cnt=0;
 for(let j=0;j<7;j++)if(m>>j&1){
  cnt++;if(!V.includes(j+1))V.push(...V.map(x=>x^(j+1)));
 }
 if(Boolean(canFail[m])!==(V.length!==8))throw Error(m);
 if(cnt===3&&!canFail[m])goodTriples++;
}
if(goodTriples!==28)throw Error("triple count");
```
