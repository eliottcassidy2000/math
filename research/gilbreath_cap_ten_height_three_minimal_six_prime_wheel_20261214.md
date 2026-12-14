# The cap-ten height-three cutoff needs exactly six residue screens

The [cap-ten cutoff](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc) rules out normalized height three at depth 31 and higher using the marked row-two gate and the wheel {3,5,7,11,13,17}. Its necessity argument previously compared 13 and 17 against the fixed base wheel. In the same marked-word model, **all six primes are essential**, even if one may use every other prime in place of an omitted one. Thus this is the unique inclusion-minimal residue wheel for the ceiling-three exclusion with that fixed row-two gate.

## The exact scope

Take half-gaps from {1,2,3,4,5}; the physical offsets use twice those values. Normalize the top row by subtracting one. The model requires its row two to have entries in {0,3}; thereafter a depth-31 value of 3 is exactly the nonzero Pascal bit. A prime screen rejects a word if its offsets fill every residue class modulo that prime. Additivity is not assumed in the top two rows. The [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) distinguish the numerical gate from its last parity read; the point here is that neither can replace the individual source colors.

For each p in {3,5,7,11,13,17}, the certificate supplies a depth-31 word that:
1. obeys the normalized row-two gate and reaches height three;
2. fills every class modulo p;
3. omits a class modulo **every** other prime.

There are 33 offsets, so only primes at most 33 need to be checked. This proves that every sufficient prime-only wheel must contain all six individually. The earlier sufficiency proof, which also handles genuine prime windows starting at small primes separately, shows that those six suffice. The certificate words are deliberately **not** admissible actual prime-gap windows; they test what an incomplete wheel would fail to exclude. Nothing is asserted about binary cooling, unbounded prime gaps, or Gilbreath's conjecture.

## Certificate

For the omissions 3,5,7,11,13,17 respectively, the physical spans are 166,186,198,218,222,202. The counts of threes in row two are 15,5,9,4,9,6. For discovery, run the marked wheel transfer with each prime in turn omitted and retain the first path at depth 31 whose complete list of residue vetoes is that singleton. The proof below does not require trusting or repeating the search.
```js
const result=(()=>{
const W=[
[3,[1,4,4,4,1,1,1,4,1,4,1,4,4,1,4,4,1,4,1,4,1,1,1,4,4,1,4,1,1,4,4,4]],
[5,[2,1,5,1,5,1,5,1,5,4,3,2,1,5,1,2,1,2,3,4,5,4,3,2,3,4,3,2,3,4,5,1]],
[7,[1,5,4,5,1,5,4,5,1,5,4,5,4,3,2,1,5,1,5,1,2,1,5,1,5,1,5,4,3,2,1,2]],
[11,[4,5,1,5,1,5,1,2,1,5,1,5,1,5,4,5,4,5,4,3,2,3,4,5,4,5,4,3,2,3,4,3]],
[13,[2,1,5,4,5,4,5,4,3,2,1,5,4,5,1,5,1,5,1,5,4,3,2,1,5,4,5,4,5,4,5,1]],
[17,[2,1,5,4,5,4,5,4,5,1,5,1,5,1,2,1,5,1,5,1,2,3,4,3,2,1,2,3,4,5,4,5]]
];
const primes=[2,3,5,7,11,13,17,19,23,29,31], result=[];
for(const [omit,w] of W){
 if(w.length!==32||w.some(x=>x<1||x>5))throw Error("wrong word");
 const offsets=[0];for(const h of w)offsets.push(offsets.at(-1)+2*h);
 const veto=primes.filter(p=>new Set(offsets.map(x=>x%p)).size===p);
 if(veto.join()!==String(omit))throw Error("wrong veto "+veto);
 let a=w.map(x=>x-1),r2=null;for(let i=1;i<=31;i++){a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));if(i===2)r2=a.slice();}
 if(a[0]!==3||r2.some(x=>x!==0&&x!==3))throw Error("wrong row");
 result.push([omit,offsets.at(-1),r2.filter(x=>x===3).length]);
}
return result;

})();
if(JSON.stringify(result)!=="[[3,166,15],[5,186,5],[7,198,9],[11,218,4],[13,222,9],[17,202,6]]")throw Error("certificate");
```
