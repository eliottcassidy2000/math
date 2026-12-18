# Optimal total modulus cost for the parity-conditioned integer budget

Start with [Hadamard's complete parity-conditioned difference sets](./gilbreath-depth118-parity-conditioned-modular-budget.md): positive differences between possible integer losses in a common parity fiber are exactly the even numbers up to K, where K=200 for four marks and K=274 for six. An added residue report mod m costs m, and the trusted parity word costs nothing further in this model. Permit any number of residue reports, with repetitions allowed; wrong reports are report faults, not a permanently corrupted sensor repeated several times.

Write r=2t+e+1 for t wrong reports and e erasures. A bank is valid exactly when every even d≤K is distinguished by at least r moduli, meaning d is not divisible by those moduli. This is equivalent to the report-deletion LCM rule by the given continuum of parity aliases.

## Exact results

| r | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Four marks (K=200) | 15 | 26 | 39 | 52 | 65 | 78 | 91 |
| Six marks (K=274) | 19 | 29 | 40 | 53 | 69 | 80 | 93 |

For four marks the formula is **13r for every r≥2**, not just the finite table. A clean read can use (3,5,7), cost 15, instead of the optimal *two-modulus* cost 22. For six marks a clean bank (3,5,11) costs 19, below the two-modulus cost 24. With one wrong report and no erasures, minimum cost is 39 or 40, attained by (3,5,7,11,13) or (5,7,8,9,11), respectively. At six marks the unique optimum of cost 53 at r=4 uses (5,7,8,9,11,13). These are scalar loss certificates, not a way to recover an entire physical append.

## An all-fault dual for four marks

Give the even differences 120,180,168,126,132,198,140 respective weights 3,2,2,1,1,1,3. Their total weight is 13. The distinctions made by any one modulus have weighted value at most its cost: for m≥13 this is immediate, and for m=1 through 12 the values are respectively

    0,0,3,2,5,3,7,8,9,5,11,5.

Summing over the bank gives the lower bound 13r, since each of these seven actual differences must be distinguished at least r times. For the upper bound, any even d≤200 is divisible by at most two of the distinct odd primes 3,5,7,11,13, because the least three-prime even multiple is 210. So (3,5,7,11) attains r=2, and appending 13 to that bank attains r=3, both at cost exactly 13r. Combine these banks for every r≥2, since 2 and 3 generate all such integers additively. This is a weighted cut certificate in the difference space, not a bound from counting candidate residues alone.

## Reproducible finite checks

It is enough to test even d>K/2 up to K: every smaller positive even d divides at least one of these, and a modulus not dividing that multiple cannot divide d. The exhaustive check enumerates sorted multisets by total cost. Moduli of the form 2m with m odd are omitted since replacement by m gives identical distinctions on the even differences and is cheaper; modulus 2 itself gives none. The stopping rule bounds the number of affordable remaining reports by remaining cost divided by the smallest allowed next modulus, so cannot omit a winning bank. The following direct code verifies the exact finite table and the stated small-bank examples.

```js
function scan(K,r,max){
 const mods=Array.from({length:max+1},(_,i)=>i),D=[];
 for(let d=2;d<=K;d+=2)if(d>K/2)D.push(d);
 const allowed=[]; for(let m=3;m<=max;m++){if(m%4===2)continue;allowed.push(m);}
 const rem=Array(D.length).fill(r),seq=[];let best=null,ways=0,cost0=0,nodes=0,examples=[];
 const inc=allowed.map(m=>D.map((d,i)=>d%m===0?-1:i).filter(i=>i>=0));
 function go(j,c){
  nodes++;
  for(let i=0;i<rem.length;i++)if(rem[i]>Math.floor(c/(allowed[j]??(c+1))))return;
  if(!c){if(rem.every(x=>x<=0)){ways++;if(examples.length<20)examples.push(seq.slice());}return;}
  for(let z=j;z<allowed.length&&allowed[z]<=c;z++){
   let m=allowed[z];if(c-m&&(c-m)<m)continue;
   for(let i of inc[z])rem[i]--;seq.push(m);
   go(z,c-m);seq.pop();for(let i of inc[z])rem[i]++;
  }
 }
 for(let b=0;b<=max;b++){go(0,b);if(ways){cost0=b;break;}}
 return {K,r,cost0,ways,examples,nodes};
}
const expected=[[15,26,39,52,65,78,91],[19,29,40,53,69,80,93]];
for(const [i,K] of [200,274].entries()){
 const row=[];for(let r=1;r<=7;r++)row.push(scan(K,r,expected[i][r-1]).cost0);
 if(row.join()!==expected[i].join())throw Error([K,row]);
}
```

Compare the [tight parity query certificate](./gilbreath-tight-reserve-simple-query-majority-threshold.md), where internal physical comparisons share a veto but cannot be reread as independent sensors; the [first joint sieve veto](./gilbreath-depth118-singleton-bank-first-joint-veto.md), where a complete group of residues has a nonlocal threshold; and the [circular weighted gluing construction](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md), where a weighted obstruction survives fractional assignment. Here the fault count prices only the named integer total. It does not imply a Gilbreath wall certificate from parity.
