# At cap four, the entire Euler word and gap histogram can agree

The [cap-three Euler cooling theorem](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md) and the [universal cap-four integer lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/d65353aad255b17b3002a379a3de8c49c1dfe7d2/abstract-concepts/gilbreath-cap-four-all-parity-words-two-lifts.md) leave a stronger observation between them: can the same parity word be hot or cold if the *whole gap histogram* and both endpoints are also known? For each of the first four full Euler tours the answer is yes already at the sharp cap four.

Take the parity word of the 39 half-gaps at each of the four [consecutive-prime starts](https://github.com/eliottcassidy2000/math/blob/e78d30a0a427825df9064d0491911a2173f0044c/research/littlewood-gilbreath-near-euler-actual-integer-heat.md), but use **synthetic** magnitudes, initially 1 on odd sites and 4 on even sites. Change one odd half-gap from 1 to 3. Placing that single 3 in different positions gives these two witnesses (zero-based indices):
 
| Actual starting prime furnishing the parity word | Hot placement (apex 2) | Cold placement (apex 0) | Number of listed integer positions that differ |
|---:|---:|---:|---:|
| 75,340,487 | 4 | 5 | 1 |
| 75,340,501 | 4 | 5 | 1 |
| 75,340,541 | 4 | 3 | 1 |
| 75,340,561 | 34 | 31 | 3 |

In each twin pair every named parity bit and Euler label agrees, the half-gap multiset agrees, and the endpoint integers agree with *each other*, not necessarily with the original prime endpoints. Moving the extra 2 between adjacent half-gaps moves just one interior listed integer by 4. Exhausting all possible single flips 1→3 or 4→2 independently in the four tapes shows that the final row's three-position displacement is minimal for this single-flip relocation model. The minimal uniform cap for these four examples is four regardless of the relocation model, since at cap three every full Euler lift cools.

## Sharp wheel-preserving dilation on a common residue class

For any odd integer w≥1, replace each synthetic half-gap h by 1+w(h−1). The first and every later integer row scales by w, while the input parity word is unchanged. This gives apex 2w versus 0, cap 1+3w, and identical listed residues **modulo 4w** between the twins: the relocated half-gap increment is 2w, so a listed point changes by 4w. For w=3 this is a cap-ten obstruction with every named value's residue mod 12 fixed. The twins have all synthetic half-gaps congruent to 1 modulo w; no claim is made that these are the original prime wheel residues.

The cutoff 1+3w is sharp within that common half-gap residue class. Below it, normalize h=(g−1)/w+1 to a positive cap-three tape with the same parity word. The cap-three theorem makes its Euler apex zero, since full coverage forces an even Pascal apex. Scaling back still gives zero, so no hot lift can occur. This is distinct from the [cap-31 swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md), where the two named mod-60 wheel and endpoint marks were the actual ones. None of these synthetic lifts concerns the wall at 2.

## Replay

The inner routine trial-divides until the 40 original consecutive primes at each start are known, then exhausts all single flips. The last loop independently computes the minimum relocation distance over both flip types.
```js
const census = function(){
const starts=[75340487,75340501,75340541,75340561];
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const apex=x=>{let depth=-1;for(let d=0;;d++){
 if(depth<0&&x.every(v=>v<=1))depth=d;
 if(x.length===1)return [depth,x[0]];
 x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
}};
return starts.map(p=>{
 const P=[];for(let q=p;P.length<40;q+=2)if(prime(q))P.push(q);
 const signs=P.slice(1).map((v,i)=>((v-P[i])/2)&1),g=signs.map(v=>v?1:4);
 const rows=[];
 for(const cap of [4,7]){
 const hist={};for(let j=0;j<g.length;j++){
  if(cap===7&&g[j]!==1)continue;
  const edit=cap===7?7:(g[j]===1?3:2);
  const z=[...g];z[j]=edit;
  const [d,a]=apex(z);const key=`${g[j]}→${edit}: ${a}`;
  (hist[key]??=[]).push([j,d]);
 }
 rows.push({cap,hist});
 }
 return {p,end:P.at(-1),g,rows};
});
};
for(const a of census()){
 const H=a.rows[0].hist;
 let d=Infinity;
 for(const k of Object.keys(H))if(k.endsWith(": 2"))
  for(const [i] of H[k])for(const [j] of H[k.replace(": 2",": 0")]??[])
   d=Math.min(d,Math.abs(i-j));
 console.log(a.p,d);
}
```
