# Exact recovery volumes for the empty six- and seven-return hub banks

The [complete obstruction lists](https://github.com/eliottcassidy2000/math/blob/16590ddd532f4295543b9a6f72d6babf7c210add/research/riemann-gilbreath-hub-complete-depth-sixteen-and-six-obstruction-clutters.md) reduce the question of restoring six-return compatibility to three minimal omission sets. The exact numbers of physical tuples restored by those omissions, keeping every other individually permissive prime, are:

| Returns | Omitted primes | Restored tuples |
|---:|:---|---:|
| 6 | 199 | 83,925,216 |
| 6 | 139, 223 | 12,607,488 |
| 6 | 193, 223 | 345,875,472 |
| 7 | 199 | 1,458,747,648 |
| 7 | 241 | 305,204,544 |
| 7 | 263 | 105,815,808 |

For six, the minimal empty banks are {199,223} and {139,193,199}, so any omission allowing survival must hit both; the three minimal ways are exactly the listed choices. For seven the same conclusion uses the [single minimal triple](https://github.com/eliottcassidy2000/math/blob/90fafb69aac71a98d7c89221f1af970289915692/research/gilbreath-hub-depth7-complete-three-prime-obstruction.md). The seven-return numbers and the six-return 199 omission independently reproduce the [prior individual deletion counts](https://github.com/eliottcassidy2000/math/blob/5ba221c4bb3b8310c4b0508476c79d98aa8f633c/research/gilbreath-hub-minimum-prime-banks-depth4-7-decision-diagram.md). The two six-return double omissions have very different recovery volumes: retaining 139 rather than 193 leaves over 27 times as many tuples.

The three restored sets at either depth are pairwise disjoint. In general, if L(A) is the language obtained by omitting A, then L(A)∩L(B)=L(A∩B): a word must pass every prime retained by either bank. Distinct minimal restoring omission sets intersect in a non-restoring omission. Thus the total number of words that can be recovered by one of the minimal repairs is exactly 442,408,176 at six and 1,869,768,000 at seven.

## Exact replay

Use the [graph and block code](https://github.com/eliottcassidy2000/math/blob/102cf40e161f4e5f104d0ad48d258b2642bd2ded/research/hardy-gilbreath-hub-unmarked-exact-four-five-six-seven-return-banks.md) through the factor check, before `let O=[[]]`. Append the [decision-diagram code](https://github.com/eliottcassidy2000/abstract-structures/blob/d69f965c4f0ed58cd8f12fd959b2c9145ee725ba/abstract-concepts/gilbreath-hub-decision-diagram-five-seven-eight.md), stopping before its `const expected` loop. Each root is a union over consistent starting phases; AND keeps the same physical tuple across primes. Pure tautologies above 180m+1 need not be included.

```js
const cases=[
 [6,137,[[[199],83925216n],[[139,223],12607488n],[[193,223],345875472n],[[223],0n]]],
 [7,158,[[[199],1458747648n],[[241],305204544n],[[263],105815808n]]]
];
for(const [m,n,rows] of cases){
 const z=solve(m);
 if(z.all!==n||z.state!==0)throw Error("full bank");
 for(const [skip,expected] of rows){
  let root=1;
  for(const [p,h] of z.roots)if(!skip.includes(p)){z.clear();root=z.apply(root,h,true);}
  if(z.count(root)!==expected)throw Error("omission "+skip);
 }
}
```

The [bridge set-cover mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md) supplies the move from minimal empty banks to minimal omission sets (hitting sets). The [March tournament transfer matrix](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) separates counting named realizations from a yes/no invariant. The [symmetric return gauge](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md) retains the physical endpoint reads. None of these counts implies actual consecutive prime windows.
