# Exact primary Schur aliases on the entire radical-30 tower

At circumference n=30t with every prime factor of t in {2,3,5}, every stable Schur alias has signed difference, up to sign and shift, exactly Heraclitus's P(z^t), with P=(z−1)²Φ₃₀. Every alias block is a doublet. Thus the [Fermi completion counter](gauss_schur_alias_fermi_completion_and_growth_20261211.md) counts **all** aliases in this tower, not merely a distinguished subfamily. The first alias winding is 13t, with exactly 2t doublets, and the maximum stable winding 15t has asymptotically 2t p(2t) doublets. This complements [Euclid's two-prime exclusion](https://github.com/eliottcassidy2000/math/commit/fa65da5f28e658462a4198884854410277f3dc20). It does not classify n with other prime support.

## Cheap local relations have unequal counts

For a signed pattern with support S of distinct ordered integer sites, let W(S) be the sum of distances to any median. This ignores signs. If W≤15, normalize the minimum site to zero; the width is at most W and hence at most 15. Exhausting these short patterns modulo Φ₃₀ gives just two nonzero possibilities up to an overall sign:

    1−z^5+z^10  (cost 10, signed mass 1);
    1+z^15      (cost 15, signed mass 2).

The replay uses 684 support sets including singletons, with 10,251 sign assignments after fixing the leading sign. The cost is nondecreasing as a support grows (minimize the same sum of nonnegative distances), so pruning is exact.

## Why only one residue chart can be occupied

Let D be the difference of two same-winding inventories. Its total signed mass and first moment both vanish. The span of its support is <n in the stable range, and the sum over its support of the distances to the common half-integer Fermi edge is at most 2r≤n.

For rad(n)=30, Φ_n(z)=Φ₃₀(z^t), by the orders of roots (or the prime-power repetition formula). Thus, if Φ_n divides D, every residue block modulo t, expressed in the variable z^t, is itself divisible by Φ₃₀. This follows also by dividing each residue block separately and using distinct residue classes for the remainder. A nonzero block with rescaled support S costs at least tW(S) in the actual common budget. Every block costs at least 10t. At most three can occur.

If three are present, all three have local cost 10 and signed masses ±1; their sum cannot vanish. If two are present and one has cost 10, the masses must be +1,−1 in some order. Reducing the signed first moment modulo t then forces equal residue labels, impossible. Otherwise, two blocks require at least 15t each and hence both are antipodal pairs of opposite signs. If their starting sites are a and b, their first-moment difference is 2(a−b); this forces a=b, again impossible. Exactly one block remains.

That single block is balanced in mass and first moment in its own scale. Its median cost is at most 30, so the median completion realizes it as an actual partition collision of winding ≤15 at circumference 30. [The exact circumference-30 census](https://github.com/eliottcassidy2000/math/commit/f2374e994e39d5bd3c8a0283a7ffbd1630e1c543) has only P up to shift/sign. This proves the classification. It also excludes a block of size ≥3: summing three oriented pair differences around a triangle would, after division by P(z^t), give a sum of three signed Laurent monomials equal to zero. Evaluation at 1 rules that out.

## Two explicit fixed-harmonic repairs

The primary harmonic plus harmonic 2 suffices: P at a primitive fifteenth root is nonzero since its only roots are 1 and the primitive thirtieth roots. The primary harmonic plus harmonic 5 gives the larger uniform gap **5**, independent of t and translation. At z=e^(πi/3), direct reduction gives |P(z)|=5 (equivalently z^−5 P(z)=2[cos(5π/3)−cos(4π/3)−cos(π)+cos(π/3)]=5). These are frequency-inventory probes, not additional raw Rule 30 generators.

```js
const phi=[1,1,0,-1,-1,-1,0,1,1], C=15, rem=[];
for(let j=0;j<=C;j++){const v=Array(C+1).fill(0);v[j]=1;
 for(let i=C;i>=8;i--)if(v[i]){const q=v[i];for(let x=0;x<=8;x++)v[i-8+x]-=q*phi[x];}
 rem.push(v.slice(0,8));}
let supports=0,checks=0;const hits=[];
const W=S=>S.reduce((s,x)=>s+Math.abs(x-S[S.length>>1]),0);
function signs(S,k,a,v){
 if(k===S.length){checks++;if(v.every(x=>x===0))hits.push([S,a]);return}
 for(const q of [1,-1])signs(S,k+1,[...a,q],v.map((x,i)=>x+q*rem[S[k]][i]));
}
function walk(S){
 if(W(S)>C)return;
 supports++;
 signs(S,1,[1],rem[0]);
 for(let j=S.at(-1)+1;j<=C;j++)walk([...S,j]);
}
walk([0]);
console.log({supports,checks,hits});
```
