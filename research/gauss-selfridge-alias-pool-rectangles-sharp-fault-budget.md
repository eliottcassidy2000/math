# Exact disjoint rectangle pooling of the 29 Selfridge aliases

Use [Parmenides's false-alias bank](https://github.com/eliottcassidy2000/each-problem/blob/4e243e86bf09df7601a22269896a654db2b32060/sierpinski-78557/marked-exponent-trie-and-fractal-cover-readout.md) and the [arithmetic Rule 90 fiber](sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md). The inputs are the true seven-prime cover and the 29 aliases. Locations are the 4×9 CRT board n→(n mod 4,n mod 9). A query selects A×B with 1<=|A|,|B|<=2 and returns the **OR of its uncovered-phase bits**. No raw phase may appear in two pools.

**Exact optimum.** With e wrong pooled reports and s announced erasures, put D=2e+s+1. For 1<=D<=4 the minimum fixed query count is 2D, using exactly 8D raw phase locations at optimum. For D>=5 no disjoint bank works. Clean classification takes two pooled reads instead of seven phase reads, but examines eight raw phases, not fewer. One wrong report and one erasure take eight pooled reads over 32 raw sites.

### Proof

The true cover yields the zero word. It is distinguishable under the stated noise iff each alias has at least D positive pool bits. On each of rows 0,1,2 there exist two aliases with dark phases entirely in that row and disjoint column sets. Row 3 also has a one-row witness. The replay below supplies the precise residue tuples. Each row must enter at least D queries, hence at least 2D rectangles. Equality means every row enters exactly D times, and every rectangle touches two rows. In rows 0,1,2, *every* incident rectangle must hit both disjoint dark subsets, so it needs two columns. Every rectangle contains at least one of those three rows, hence all at equality have four cells. A four-phase dark set on row 0 rules out D>=5 for any disjoint bank.

The column pairs whose two full mod-9 fibers reject every alias are exactly the sixteen edges of the complete bipartite graph on {0,2,5,8} and {1,3,4,7}; column 6 is isolated. Take D disjoint edges of this graph, for example the first D from (0,1),(2,3),(4,5),(7,8). For each edge use its Cartesian products with rows {0,1} and {2,3}. Every alias is hit at least once per edge, and no phase is repeated.

For the **six coarse aligned cylinders only**, taking one mod-2 class and one mod-3 class gives six disjoint pools of six sites. Two clean queries suffice (both mod-2 classes with the mod-3 class 0); one erasure needs all six; these six cannot withstand even one wrong reply. This is a limit of that specific aligned observer, not of arbitrary subdivisions.

### Exact replay

Use the two tails already proved in the earlier arithmetic-fiber note. The replay checks the lower-bound rows, the full-fiber pair graph, and the aligned observers.

```js
const P=[3,5,7,13,19,37,73],K=[];
const T=[[5,11,8,6,72],[3,11,11,6,9]];
for(const [t,R] of T.entries())for(let a=0;a<3;a++)for(let b=0;b<5;b++){
 const r=[a,b,...R];if(P.every((p,i)=>78557%p===r[i]))continue;
 K.push({t,a,b,r});
}
const pow=P.map(p=>Array.from({length:36},(_,i)=>Number((2n**BigInt(i))%BigInt(p))));
const dark=r=>Array.from({length:36},(_,i)=>i).filter(i=>P.every((p,j)=>(pow[j][i]*r[j]+1)%p!==0));
const darks=K.map(({r})=>dark(r)), W=[
 [0,0,1,1,"1,3,4,7"],[0,1,1,1,"0,2,5,6,8"],[1,0,2,3,"1,3,4,6,7"],
 [1,1,2,0,"0,2,5,8"],[2,0,1,4,"1,3,4,7"],[2,1,1,4,"0,2,5,6,8"],[3,0,2,2,"1,3,4,6,7"]];
for(const [row,t,a,b,C] of W){
 const D=darks[K.findIndex(k=>k.t===t&&k.a===a&&k.b===b)];
 if(!D.every(n=>n%4===row)||D.map(n=>n%9).sort((a,b)=>a-b).join()!==C)throw Error("row witness");
}
const L=[0,2,5,8],R=[1,3,4,7];
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++){
 const F=darks.every(D=>D.some(n=>n%9===a||n%9===b));
 if(F!==(L.includes(a)&&R.includes(b)||L.includes(b)&&R.includes(a)))throw Error("full pair graph");
}
for(let need=1;need<=3;need++){
 let best=Infinity;
 for(let mask=0;mask<64;mask++)
  if(darks.every(D=>new Set(D.map(n=>3*(n%2)+n%3).filter(i=>mask>>i&1)).size>=need))
   best=Math.min(best,mask.toString(2).replaceAll("0","").length);
 if(best!==[2,6,Infinity][need-1])throw Error("coarse cylinder");
}
```

These are finite named-board results, not a theorem about unrestricted covering primes or about the smallest Sierpiński number.

## Exact feedback budget: six with one wrong and one erased

Use row shores A={0,1} and B={2,3} and the four column pairs (0,1),(2,3),(4,5),(7,8). There is an additional identity: **the four rectangle queries on the same shore are four disjoint copies of one logical question**, simultaneously for all 29 aliases and the true cover. With the alias order in the replay, the four OR masks on A are all 520089087 and on B all 31383487. Their OR is 536870911 (all 29 aliases). Thus two logical bits encode the test: the cover has (0,0) and no false alias does. Any differing rectangle still costs four raw locations; the copies are separate physical observations.

For no wrong replies, two successful reads (one from either shore) detect coverage, and s erasures add exactly s attempts for 0<=s<=3. The lower bound is to erase the first s attempts and use the clean two-read lower bound. Four physical copies per shore suffice.

With one wrong reply and no erasures, **five adaptive reads are necessary and sufficient**. On the all-zero transcript every alias must differ at least twice, so each row is touched at least twice. A four-read scheme would touch every row exactly twice. The final query touches at least one row, and a one-row alias in that row must answer positively both times that row is touched. Change only the fourth answer of the all-zero transcript to positive. The same three earlier queries occur, and the resulting transcript is compatible both with the cover (the fourth answer is the lie) and with that alias (its earlier positive answer was flipped). Thus four is impossible. For the upper bound read shore A twice; two ones prove noncover, two zeros certify A=0, and disagreement spends the lie so a third A and one B decide. In the two-zero case take a majority of three B reports.

With one wrong reply and one erasure, **six adaptive reads are necessary and sufficient**: erase the first query for the lower bound, and skip the single erased attempt in the five-read strategy for the upper bound. Each shore has up to three successful attempts plus the erased one, within its four-copy budget. These are optimal feedback budgets for the entire rectangle class above, not just for the displayed eight rectangles. The 4-hole alias also blocks 2e+s>=4 adaptively: on a common transcript of that alias and the cover, each disjoint distinguishing query consumes a new dark phase, and at most four such responses can be split into the two lie budgets and the shared erasures.
