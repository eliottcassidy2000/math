# Sparse Pollock digit chains: radix 628⅔ on eight distinct slots

The [sparse-digit interval recurrence](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) upgrades a fixed-moment chain of width W and maximum gap g to effective radix 1+W/g. On the two original named fibers I checked all gap thresholds: the quoted 69.5 and 108 are exact on those fibers, with 404 and 653 different outputs respectively. Changing the moments gives stronger finite blocks:

| Slots | Index sum S | Square sum Q | Chain endpoints | Max gap | Different outputs in chain | Effective radix |
|--:|--:|--:|--:|--:|--:|--:|
| 5 | 96 | 2662 | 13241–15185 | 90 | 42 | 22.6 |
| 6 | 120 | 3056 | 13797–15435 | 18 | 285 | 92 |
| 7 | 120 | 2954 | 13131–15252 | 10 | 782 | 213.1 |
| 8 distinct | 160 | 4704 | 25493–29259 | 6 | 1695 | 1886/3 |
| 9 distinct | 155 | 4021 | 19480–22246 | 4 | 1435 | 692.5 |

Here the sorted positive indices x are restricted to finite caps (45,50,48,50,45), which suffices for all the witnesses, and outputs are ΣT_(x−1)=(Σx³−S)/6. The new rows are finite witnesses, not global optimality claims. The eight-slot rate 8/log(1886/3) beats the nine-slot rate 9/log(692.5) for total slots per logarithmic interval growth. The first row has five slots *per block*, not five slots for a whole interval.

## Exact octahedral transfer, including the residue gap

For positive x, O_x=4T_(x−1)+x. Therefore each entire same-moment chain transfers with width and gap both multiplied by four: its radix is unchanged. A fixed-index-sum octahedral bank alone can never give a literal interval of length two, since all its outputs are S mod 4.

One extra octahedral slot suffices to remove that obstruction. If the main tetrahedral bank covers L consecutive outputs, the transferred main octahedral bank covers C+4j, 0≤j<L, for a fixed C. Append one of O_1,O_2,O_3,O_4=(1,6,19,44). They occupy all four residues. For L≥11 the resulting set contains every integer from C+41 to C+4L, with both adjacent values missing; this is a consecutive interval of length 4L−40. Indeed, each selector fills its own residue from C+O_i to C+O_i+4(L−1). If distinct indices are required, translate the main block indices above 4 before transferring. Translation contributes one common shift because S and Q are fixed, and the selector then cannot collide with any main index.

Consequently the same logarithmic slot rates and cube-root index budgets apply to actual consecutive octahedral intervals, after a constant number of seed or selector slots. This is interval construction with a growing slot budget, not either fixed-slot Pollock conjecture.

## Exact witness replay (Node.js)

```js
function verify(k,S,Q,g,lo,hi,strict,cap,expected){
 const U=new Set;
 function go(a,n,s,q,c){
  if(!n){if(!s&&!q){const j=(c-S)/6;if(lo<=j&&j<=hi)U.add(j);}return;}
  if(n*q<s*s||s>n*cap-strict*n*(n-1)/2)return;
  for(let x=a;x<=cap&&n*x+strict*n*(n-1)/2<=s&&x*x<=q;x++)
   go(x+strict,n-1,s-x,q-x*x,c+x**3);
 }
 go(1,k,S,Q,0);
 const a=[...U].sort((x,y)=>x-y);
 if(a.length!==expected||a[0]!==lo||a.at(-1)!==hi||a.some((v,j)=>j&&v-a[j-1]>g))throw Error("chain");
 return 1+(hi-lo)/g;
}
const examples=[
 [5,96,2662,90,13241,15185,0,45,42],
 [6,120,3056,18,13797,15435,0,50,285],
 [7,120,2954,10,13131,15252,0,48,782],
 [8,160,4704,6,25493,29259,1,50,1695],
 [9,155,4021,4,19480,22246,1,45,1435]
];
for(let L=11;L<=150;L++){
 const X=new Set;for(let j=0;j<L;j++)for(const o of [1,6,19,44])X.add(4*j+o);
 if(X.has(40)||X.has(4*L+1))throw Error("selector endpoints");
 for(let x=41;x<=4*L;x++)if(!X.has(x))throw Error("selector hole");
}
console.log(examples.map(a=>verify(...a)));
```
