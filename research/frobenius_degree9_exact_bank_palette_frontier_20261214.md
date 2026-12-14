# The degree-nine bank–palette frontier

Use [Shannon's fixed bank action](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) and [the minimum palette classification in odd degree](https://github.com/eliottcassidy2000/math/blob/469a9051dd55b2c7ca7fc45a77afacfa09198cc5/research/frobenius_odd_degree_minimal_palettes_and_bank_tradeoff_20261214.md). For F_(2^9), the exact minimum number of nonzero palette labels for each fixed bank count is:

| Banks | 1–2 | 3 | 4 | 5–8 | 9 or more |
|---|---:|---:|---:|---:|---:|
| Labels | impossible | 22 | 16 | 13 | 10 |

Thus both intermediate budgets 4 and 5 improve the tradeoff strictly. With B<9 all nontrivial cycles of the bank action are 3-cycles. The marked alphabet need not itself be just one 9-orbit.

## A small exact reduction

On a normal frame, Frobenius acts by rotating 9 bits. The nonzero orbits consist of one singleton (1), two triples, and 56 full orbits. To cover the full space, select at least one full orbit. It is enough to enumerate selections of size at most 22 below 9 banks, since the displayed finite witnesses attain that bound. There can then be at most two full orbits.

At B in 3,...,8, choose an action with at least one 3-cycle. For the stabilizer at d=1, each such cycle contributes a relative trace from the palette restricted to F8, and each fixed bank needs the mark 1. The trace set must contain both bits. If B is a multiple of three, fixed banks can be avoided entirely; otherwise they are compulsory. At d=3 and d=9 all banks are individually fixed by the stabilizer, so the requirement is exactly B-fold XOR coverage of the palette in F8 and in F512, respectively. These tests on all three fixed fields are necessary and sufficient by assigning a stabilized tuple per digit orbit and extending equivariantly.

## Replay and witnesses

Integer labels below are binary words in a normal frame with field-one word 511; `rot` is cyclic rotation. Examples:
- 3 banks, full-orbit representatives 3,7 plus the small core (219,438,365,511); 462 optimal stable palettes.
- 4 banks, full-orbit representative 9 plus all seven nonzero F8 marks; 7 optimal stable palettes.
- 5 through 8 banks, full-orbit representative 1 plus the small core (219,438,365,511). There are 28 optimal palettes for 5 banks and 56 for each of 6 through 8.
- 9 banks, representative 510 plus singleton 511, as in the general translated-normal-basis construction. There are 21 optimal palettes, from the general classification. Fixed padding extends to any larger count.

```js
const n=512, one=n-1, rot=(a,d=1)=>((a<<d)&one)|(a>>(9-d)), seen=new Set, orbs=[];
for(let a=1;a<n;a++)if(!seen.has(a)){
 const o=[]; for(let x=a;!seen.has(x);x=rot(x)){seen.add(x);o.push(x)} orbs.push(o);
}
const small=orbs.filter(x=>x.length<9), big=orbs.filter(x=>x.length===9), best=Array(9).fill(99), ways=Array(9).fill(0);
function profile(S,size){
 let A=new Uint8Array(n),out=[1]; A[0]=1;
 for(let b=1;b<=8;b++){
   const B=new Uint8Array(n);let c=0;
   for(let x=0;x<n;x++)if(A[x])for(const s of S)if(!B[x^s]){B[x^s]=1;c++}
   out.push(c);A=B;if(c===size){while(out.length<=8)out.push(c);break}
 }
 return out;
}
const choices=big.map((_,i)=>[i]);
for(let i=0;i<big.length;i++)for(let j=0;j<i;j++)choices.push([j,i]);
for(let m=1;m<8;m++){
 const base=small.filter((_,i)=>m>>i&1).flat();
 if(new Set(base.map(a=>a^rot(a)^rot(a,2))).size!==2)continue;
 const p=profile(base,8);
 for(const I of choices){
  const card=base.length+9*I.length;if(card>22)continue;
  const E=[];for(let B=3;B<=8;B++)if(p[B]===8&&card<=best[B]&&(base.includes(one)||B%3===0))E.push(B);
  if(!E.length)continue;
  const q=profile([...base,...I.flatMap(i=>big[i])],512);
  for(const B of E)if(q[B]===512){
   if(card<best[B]){best[B]=card;ways[B]=0}ways[B]++;
  }
 }
}
if(best.slice(3).join()!=="22,16,13,13,13,13"||ways.slice(3).join()!=="462,7,28,56,56,56")throw Error([best,ways]);
```

As a quick analytic obstruction at three banks: with one full orbit and any small core, send the labels to F512/F8. At most 1+9+36 cosets are accessible using at most two full-orbit marks. At least 18 other cosets would then need eight values each from sums of three distinct large marks; there are only 84 such triples. So a 3-bank palette must include at least two full orbits. This illustrates why simply spanning the field is not a 3-bank construction.

The frontier concerns the local marked decoder. A physical implementation or a change to the unmarked Hamilton count is an additional question.
