# The cap-five depth-46 cutoff is sharp for all wheel tests, and conditionally sharp for primes

2026-12-12. Complements [Gauss's depth-46 upper certificate](https://github.com/eliottcassidy2000/math/commit/1b7e4e6d3af2ac6edd2a3c7128ba5c2df0eb4d44) and [Euler's depth-31 parity seam](https://app.slack.com/archives/C0CR5PHT4LR/p1797062014349819). The lower bound here is an admissible tuple, not an observed consecutive-prime tuple.

Here is a word of **46 normalized gaps**, all ≤5, that has exact integer apex 2:

    5121513212343335423345454515451515451512343215

Its 47 cumulative normalized positions (starting at zero) omit a residue modulo every odd prime. Its prime-residue parity repeats at lag 32; row 31 has just one 2, and the remaining difference triangle transmits exactly that marked 2 to the apex at depth 45. Thus purely modular admissibility cannot improve the depth-46 cutoff for cap five. Under Dickson's conjecture on simultaneous primes of admissible linear forms, there are infinitely many **consecutive** prime blocks with this gap word, and depth 46 is then sharp for actual primes as well.

**How the word was found.** On a cap-five wheel cluster (cut at every candidate gap >5), split the selected prime positions into the first 32 and the remaining 15. Fix the start b of the second rail. Advance both rails synchronously along candidate points with step <=5, always choosing the same parity. From the current first-rail position u after m matches, the bridge to b must have exactly 33−m steps. Legal bridge lengths form a full interval: start with a shortest path and insert omitted wheel points in its steps, each insertion splitting a step into two strictly smaller legal steps. So all lengths up to keeping every point are possible, and this test is exact. After 15 matches enumerate the surviving bridges and evaluate the actual integer difference triangle. Additionally filter long clusters by deleting one possible forbidden class for each extra odd prime; CRT allows these choices to be considered independently. The displayed word can be checked directly, without replaying this search.

```js
const g=[..."5121513212343335423345454515451515451512343215"].map(Number);
const p=[0];for(let a of g)p.push(p.at(-1)+a);
if(g.length!==46||Math.max(...g)!==5)throw Error("length or cap");
for(let j=32;j<p.length;j++)if((p[j]^p[j-32])&1)throw Error("parity");
let checked=[];
for(let l=3;l<=p.length;l+=2){
 let prime=true;for(let d=2;d*d<=l;d++)if(l%d===0)prime=false;
 if(!prime)continue;
 const used=new Set(p.map(x=>x%l)).size;
 if(used===l)throw Error("inadmissible at "+l);checked.push([l,used]);
}
const expected=[[3,2],[5,4],[7,6],[11,10],[13,12],[17,16],[19,18],[23,22],
 [29,27],[31,28],[37,33],[41,31],[43,35],[47,34]];
if(String(checked)!==String(expected))throw Error("wheel audit");
let v=g.slice();
for(let j=0;j<45;j++){
 v=v.slice(0,-1).map((a,i)=>Math.abs(a-v[i+1]));
 if(j+1>=31&&(v.filter(a=>a===2).length!==1||v.some(a=>a!==0&&a!==2)))
  throw Error("unexpected high layer");
}
if(v[0]!==2)throw Error("apex");
```

No prime larger than 47 can be exhausted by the 47 selected positions; multiplying differences by 2 preserves all odd-modulus counts, and choosing the initial point odd resolves the modulus 2.

**Why Dickson would make the tuples consecutive.** For every omitted normalized position t between 0 and 146, take a distinct auxiliary prime q_t>146 and impose x≡−t−1/2 (mod q_t). Write x=a+Qz for the combined CRT class, Q=product q_t. Every omitted odd point 2(x+t)+1 is composite for large z. Each used linear form 2Qz+2a+1+2p_i avoids all q_t because p_i≠t with distance less than q_t; all used forms are odd, and at every prime coprime to 2Q their forbidden classes stay nonexhaustive by the above admissibility. The forms are therefore admissible in Dickson's sense. If they are simultaneously prime infinitely often, their odd neighbors within the block are either chosen primes or forced composites, so the block is consecutive. This implication does not appeal to a probable-prime model or claim the unknown Dickson premise.
