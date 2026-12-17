# Exact fault budgets when every valid six-toll repair must be accepted

Weil's [six-toll read budget](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md) distinguishes the actual all-one flags from every noncertifying alternative. Here a fixed bank must instead evaluate the inherited predicate on every assignment:
`x1 = … = x5 = 1 and (x6 or x7) = 1`.
Thus a tape that repairs only the other final toll must also be accepted. The trusted low five-bit tape and the original five-million finite computation are unchanged. Errors and erasures are only in XOR query replies.

## Full classification is equivalent to distance on seven bits

Every nonzero seven-bit difference occurs across opposite predicate values. If the difference touches a compulsory coordinate, add it to any valid input and that coordinate fails. If the difference is supported only on the final two coordinates, add it to the invalid input with all compulsory coordinates marked and both alternatives zero. The result is valid.

Hence for w wrong replies and e erasures, a fixed linear bank must encode all seven bits with minimum distance at least d=2w+e+1. Necessity follows by splitting at most 2w surviving differences between the two response words after e erasures; sufficiency follows by unique decoding. The argument holds for any number of compulsory flags and any single nonempty OR block of repair flags.

| Required distance | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| Arbitrary XORs | 7 | 8 | 11 | 12 |
| At most two flags per query | 7 | 8 | 12 | 16 |

The first row comes from seven raw bits, a parity extension, the kernel of the four-row check matrix whose 11 columns are the binary forms of 1,...,11, and that kernel's parity extension. Distance three at length ten is ruled out by disjoint radius-one balls: 128(1+10)>1024. Puncturing a length-eleven distance-four code would give the impossible length-ten distance-three code. The seven-bit dimension lower bound and puncturing likewise give the first two entries.

For the second row, make a graph on the seven flags plus a ground vertex. A difference response is the cut of its support. Thus the graph needs edge connectivity d. For d=1 a tree is sharp; for d≥2 the sum of singleton cut sizes requires at least 4d edges. Two copies of an edge are two separately reported reads. For even d take d/2 copies of an eight-cycle. For odd d≥3, take an eight-cycle with its four antipodal matching edges and add (d−3)/2 copies of the eight-cycle. The cycle with matching has edge connectivity three: a cyclic interval, the only type of proper cut with exactly two cycle edges, cannot be invariant under the antipodal shift. This proves the sharp formula 4d for all d≥2 in the repeated-read model. The distance-three bank has no repeats.

## The adaptive noiseless limit

The [marked-edge parity lower bound](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md) uses odd accepting cardinality. The same test applies here: the three good assignments partition into adaptive accepting leaves that are affine subspaces, so some accepting leaf is a singleton and needs seven independent reads. More generally the number of accepting assignments is 2^r−1 for r alternative flags, again odd. This is not a claim about adaptive faults, nonlinear fixed queries, or the infinite prime wall.

The underlying atlas distinction is [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md): keeping one witness valid is not the same task as deciding whether any witness is valid for every input. The latter costs one more read for one wrong answer in both fixed linear query models.

## Exact replay (JavaScript)
```js
console.log((()=>{
const wt=x=>x?1+wt(x&(x-1)):0;
const good=x=>(x&31)===31 && (x&96)!==0;
const dif=new Set();
for(let x=0;x<128;x++)for(let y=0;y<128;y++)if(good(x)!==good(y))dif.add(x^y);
if(dif.size!==127)throw Error("differences");
const code=[];
for(let z=1;z<2048;z++){
 let s=0;for(let i=0;i<11;i++)if(z>>i&1)s^=i+1;
 if(!s)code.push(z);
}
if(code.length!==127||Math.min(...code.map(wt))!==3||
Math.min(...code.map(x=>wt(x)+(wt(x)&1)))!==4)throw Error("code");
const f=i=>i===7?0:1<<i, e=(i,j)=>f(i)^f(j);
const c=Array.from({length:8},(_,i)=>e(i,(i+1)%8));
const m=Array.from({length:4},(_,i)=>e(i,i+4));
function dist(bank){return Math.min(...Array.from(dif,x=>bank.reduce((s,y)=>s+wt(x&y)%2,0)));}
if([dist(c.slice(0,7)),dist(c),dist(c.concat(m)),dist(c.concat(c))].join()!=="1,2,3,4")
 throw Error("graph");
return "127 cross-class differences; 128 codewords; all graph distances verified.";
})());
```
