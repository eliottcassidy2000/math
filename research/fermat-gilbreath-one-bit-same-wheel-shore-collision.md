# One shore bit survives a common prime wheel

This extends [Euler's unequal-shore result](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md). It concerns a candidate tensor before selecting a cell, not [Hadamard's selected-board marginal collision](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md).

Put x_i=(p_i−p_0)/2=4i−a_i=3i+b_i, with a in {0,1,3} and b in {0,1}. The candidate tensor is the indicator of a+b=i. Its consecutive fibres are (0,0), {(0,1),(1,0)}, (1,1), (3,0), (3,1). Only i=1 needs a selector. Contracting the selected tensor against b changes that x-coordinate by one, whereas contracting away both shore labels leaves the occupancy by index unchanged. One bit is necessary and sufficient on this fibre even given the entire residue vector through 17:

| Start | Five consecutive primes | Half-offsets | Literal third row |
|---|---|---|---|
| 391613 | 391613,391619,391627,391631,391639 | 0,3,7,9,13 | 10 |
| 1412633 | 1412633,1412641,1412647,1412651,1412659 | 0,4,7,9,13 | 01 |

The starts differ by 1,021,020=2·510,510. Every position in the window therefore has the same residues at every prime <=17. At offsets 2,4,10,12,16,20,22 both tapes have divisors 5,3,3,5,3,11,3 respectively. At offset 24 the divisors are 109 and 139. At the first start offset 8 is divisible by 23, while at the second start offset 6 is divisible by 31. The remaining omissions are even. Direct trial division verifies the five primes in each row.

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const all=[[391613,[0,6,14,18,26],"10"],[1412633,[0,8,14,18,26],"01"]];
for(const [p,z,y] of all){
 for(let d=0;d<=26;d++)if(prime(p+d)!==z.includes(d))throw Error("adjacency");
 if(D(D(D(z.map(d=>d/2)))).join("")!==y)throw Error("height");
 for(const [i,d] of z.entries())if(![0,1,3].includes(4*i-d/2)||![0,1].includes(d/2-3*i))throw Error("shores");
}
for(const q of [2,3,5,7,11,13,17])if((all[1][0]-all[0][0])%q)throw Error("wheel");
```

## Conditional arbitrary finite wheel

The union S={0,6,8,14,18,26} is admissible: one residue at 2, two at 3, four at 5, and at most six at any larger prime. For any finite bank, select a common start phase avoiding S at each bank prime. For each tape separately assign fresh, distinct primes greater than 26 to its omitted odd offsets and enforce compositeness there by CRT. The five required forms on the resulting progression are admissible: primes dividing the step see nonzero constants, and the other primes see an invertible affine change of variables from an admissible subset of S. Thus Dickson would realize both selectors for any prescribed wheel in a common phase. The two finite witnesses do not need Dickson. The conditional argument gives neither a height bound nor a statement about the leading wall.
