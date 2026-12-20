# Sharp reset words for a bounded absolute-difference row

Inspired by [Rule 30 inverse resets](https://github.com/eliottcassidy2000/abstract-structures/blob/0220c8874dd8d41c3d1409de48b01595649f2742/abstract-concepts/rule30-seven-layer-reset-and-splicing.md), consider the absolute-difference inverse when the predecessor row is known to lie in {0,…,H}. The right boundary is unknown. Read adjacent differences from right to left, keeping all compatible predecessor values. A reset means there is at least one compatible lift, and the final left value is uniquely determined. Unlike a deterministic reset, infeasible lifts are dropped; a later read can split a singleton again.

* Odd H never allows a reset. Reflection j↦H−j preserves every difference and fixes no integer.
* For even H=2n>0 the unique shortest word is **(H,n)**, of length two.
* If the symbol H itself is forbidden, the shortest length is **four** for every even H≥4. One reset word is **(H−1,n,n+1,n)**. For H=2 no word avoiding H works.
* Every compatible predecessor lift of any reset, however long, must hit **both endpoints 0 and H**, not just the forced left midpoint. In particular no reset at all can occur on a strictly positive raw half-gap row of actual primes, under any valid bound H.

## Proof

Every reachable endpoint set is reflection invariant, so a singleton must be n. From a free boundary the set after reading d is [0,H−d] ∪ [d,H]. It always contains 0,H. The only possible second read for a singleton is consequently n. Unless d=H, the first set also contains 1, which gives an output n+1. Reading H first gives just {0,H}, and reading n from these resets.

When H is forbidden, after any two reads d,e the possible set contains e,e+1: the first set contains 0,1, and e≤H−1. A final read f that reaches n must satisfy f≤n. Every starting value then has some legal successor, so a singleton output would require the pre-read set to be contained in {n−f,n+f}, which cannot contain adjacent integers (also not for f=0). Hence length three is impossible. For n≥2 the exhibited four reads give {0,1,H−1,H}, then {n−1,n,n+1}, then {0,H}, then {n}; all four symbols are less than H. At H=2, reads 0 and 1 both preserve the full three-point set. Finally if a compatible predecessor lift avoids 0, translate it all down by 1; if it avoids H, translate it all up by 1. In either case the difference word stays identical but the recovered left boundary changes, contradicting uniqueness.

## Consecutive-prime examples at the first possible depth

Take row zero to be the half-gaps between consecutive odd primes and apply the absolute-difference operator. At depth two, all four caps below have example resets *without* reading their maximal symbol. The four differences in the last column are listed left to right, so read them in reverse.

| H | consecutive-prime block endpoints | depth-one predecessor | depth-two word |
|---:|---:|---|---|
| 4 | 266891–266933 | 2,4,1,3,0 | 2,3,2,3 |
| 6 | 21881–21961 | 3,0,5,1,6 | 3,5,4,5 |
| 8 | 111721–111779 | 4,8,1,5,0 | 4,7,4,5 |
| 10 | 54421–54497 | 5,0,7,2,10 | 5,7,5,8 |

These are the earliest such starts for each named cap at depth two among primes below 2,000,000. The depth-two counts in cap order are 2,7,6,6. Exact replay:

```js
const M=2000000, seen=new Uint8Array(M+1), p=[];
for(let i=2;i<=M;i++)if(!seen[i]){
 p.push(i);for(let j=i*i;j<=M;j+=i)seen[j]=1;
}
const gap=Int16Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const a=D(gap), b=D(a), data={};
for(let i=0;i+3<b.length;i++){
 const H=Math.max(...a.slice(i,i+5));
 if(![4,6,8,10].includes(H))continue;
 let S=(1<<(H+1))-1;
 for(let j=3;j>=0;j--){
   const d=b[i+j]; if(d===H){S=0;break;}
   S=((S<<d)|(S>>d))&((1<<(H+1))-1);
 }
 if(S!==(1<<(H/2)))continue;
 if(!data[H])data[H]=[0,p[i+1],p[i+7]];
 data[H][0]++;
}
if(JSON.stringify(data)!=='{"4":[2,266891,266933],"6":[7,21881,21961],"8":[6,111721,111779],"10":[6,54421,54497]}')throw Error(JSON.stringify(data));
```

This identifies genuine finite prime-array resets away from the prime-2 wall and a necessary boundary mark for any further inverse argument. It does not prove a global cap or that a reset eventually appears at any prescribed address.
