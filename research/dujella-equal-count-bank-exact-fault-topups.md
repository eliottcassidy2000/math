# Fault top-ups for the three equal-count Dujella places

Use the five named marks, row masks and 256 equidistributed good-prime types from the [marked place-bank computation](https://github.com/eliottcassidy2000/math/blob/be4299e6fc275e6bc81f5fdd555c79b63624738e/research/dujella-marked-2-descent-minimum-place-banks.md). Start with 53,59,73, the three [equal-64-point reductions](https://github.com/eliottcassidy2000/math/blob/1639292012397c6e079e71e58f5c76bc07cb02a3/research/dujella-marked-torsion-three-reduction-seams.md). A fault occurs at a whole place (both rows). The distance of a nonzero mark is the number of places whose pair of linear evaluations is nonzero. This is the same counting convention as [the two-Fano fault budget](https://github.com/eliottcassidy2000/math/blob/f4c24b5f38b13f3da4d121ed8db2218451a01b78/research/project11-two-fano-optimal-replication-and-dual-fault-budgets.md), here with arithmetic restrictions on allowable rows.

**One erasure.** Exactly one extra good prime is necessary and sufficient, and the good primes that work have density 15/32. Indeed the only weight-one marks are 16,24,31, with the least-significant bit first in the original basis. The new place must see all three. All three conditions hold for precisely 120 of the 256 types (30/64 after dividing by four; equivalently 15/32). Prime 11 works.

**Two erasures or one wrong place.** Exactly two extra good primes are necessary and sufficient. Both places must see all three weight-one marks. Their union must see all fifteen weight-two marks, and the remaining marks have adequate distance already. There are 2,928 ordered type pairs satisfying these exact tests, so the limiting density among ordered pairs of distinct good primes is 183/4096. Primes 11 and 13 work, as do 11 and 19 or 11 and 31. Fewer than five total places cannot have distance three: after two erasures at most two places survive, giving at most four rows for the five-dimensional marked space. Distance three corrects one whole-place error by uniqueness within Hamming radius one. These are results for a fixed marked frame, not an unbounded height or a new arithmetic realization.

The replay exhausts the 256 joint Legendre types using the two relations in the pinned computation; equidistribution is used only for the density, not the minimum or the explicit examples.

~~~js
const parity=x=>{let v=0;while(x){v^=1;x&=x-1}return v};
const hit=([a,b],x)=> +(parity(a&x)||parity(b&x));
const bank=[[1,2],[5,30],[15,9]], types=[];
for(let a=0;a<32;a++)for(let b=0;b<32;b++)if(!(parity(a&7)^parity(b&7))&&!(parity(b&9)^parity(a&22)))types.push([a,b]);
const weights=Array.from({length:31},(_,i)=>bank.reduce((s,p)=>s+hit(p,i+1),0));
const mask=(p,w)=>weights.reduce((m,d,i)=>m|(d===w&&hit(p,i+1)?1<<i:0),0);
const target=w=>weights.reduce((m,d,i)=>m|(d===w?1<<i:0),0);
const eligible=types.filter(p=>mask(p,1)===target(1));
let n=0;for(let a of eligible)for(let b of eligible)if((mask(a,2)|mask(b,2))===target(2))n++;
console.log({singleton:weights.flatMap((w,i)=>w===1?[i+1]:[]),weight2:weights.flatMap((w,i)=>w===2?[i+1]:[]),eligible:eligible.length,orderedPairs:n});
const rows=[[11,[23,26]],[13,[16,8]],[19,[18,25]],[23,[26,31]],[31,[5,21]]];
for(let [p,a] of rows)for(let [q,b] of rows)if(q>p&&eligible.some(v=>String(v)===String(a))&&eligible.some(v=>String(v)===String(b))&&(mask(a,2)|mask(b,2))===target(2))console.log([p,q]);
~~~
