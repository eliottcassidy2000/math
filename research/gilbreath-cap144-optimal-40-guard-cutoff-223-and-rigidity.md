# Cap-144: an optimal 40-guard bank stopping at prime 223

[Hadamard’s 39 exclusion](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) and the subsequent [cutoff-233 bank](https://github.com/eliottcassidy2000/math/blob/3043cf2212d94ae32df8723fec825eb22c02b8ba/research/gilbreath-cap144-exact-40-guards-cutoff-233.md) fix the cardinality objective. The following bank has the same 40 additional guards and all its primes are at most **223**. It has 18 promotions covering 101 of the 145 sites remaining after 3,5,7, and 22 distinct two-site guards on the remaining 44. It uses no singleton. Any bank at cutoff 211 or below must exchange **at least four guards** from this bank. This is a local exchange exclusion, not a proof that 223 is the least possible cutoff.

## Direct certificate and exact local replay

The capped search used the published promotion normal form with its prime list restricted to at most 229, and returned the bank below. The endpoint 223 is 229-search output, not the cap supplied to the search. The direct check is independent of the traversal. The exchange test uses *all* legal residues in the smaller bank, including singletons. Any replacement must remove the (223,8) guard. After preserving the others, recursively guard the outstanding uncovered sites; at a chosen site each candidate prime has exactly one possible residue, so the recursion is exhaustive. The minimum one-row removal exposes exactly {8,231}, whose difference is 223. The higher tests check 39 two-row drops and 741 three-row drops.

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], F=[[3,1],[5,4],[7,2]], H=341;
const promo=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,6],[37,4],[41,19],[43,38],[47,16],[53,47],[59,23],[61,3],[67,21],[71,42],[79,53],[89,35]];
const pairs=[[127,4],[149,96],[197,123],[107,58],[73,27],[83,37],[199,77],[109,71],[101,5],[157,95],[113,108],[97,48],[191,75],[173,87],[139,19],[223,8],[151,92],[181,146],[131,16],[103,85],[163,62],[193,122]];
const bank=[...promo,...pairs];
const X=Array.from({length:H+1},(_,i)=>i).filter(i=>!W.includes(i)&&!F.some(([p,r])=>i%p===r));
const isp=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const legal=(p,r)=>W.every(w=>w%p!==r);
const left=X.filter(i=>!promo.some(([p,r])=>i%p===r));
const hit=pairs.map(([p,r])=>left.filter(x=>x%p===r));
if(bank.length!==40||new Set(bank.map(([p])=>p)).size!==40||Math.max(...bank.map(([p])=>p))!==223||
  ![...F,...bank].every(([p,r])=>isp(p)&&legal(p,r))||X.length!==145||left.length!==44||
  hit.some(a=>a.length!==2)||new Set(hit.flat()).size!==44)throw Error("invalid bank");

const P=Array.from({length:212},(_,p)=>p).filter(p=>p>7&&isp(p));
const must=bank.findIndex(([p])=>p===223);
function replace(drop){
 const keep=bank.filter((_,i)=>!drop.includes(i)), used=new Set(keep.map(([p])=>p));
 const rest=X.filter(x=>!keep.some(([p,r])=>x%p===r));
 const choices=new Map(rest.map(x=>[x,P.filter(p=>!used.has(p)&&legal(p,x%p))]));
 function cover(todo,k){
   if(!todo.length)return true;
   if(!k)return false;
   const x=todo.reduce((a,b)=>choices.get(a).filter(p=>!used.has(p)).length<=choices.get(b).filter(p=>!used.has(p)).length?a:b);
   for(const p of choices.get(x))if(!used.has(p)){
      used.add(p);
      const yes=cover(todo.filter(y=>y%p!==x%p),k-1);
      used.delete(p);
      if(yes)return true;
   }
   return false;
 }
 return cover(rest,drop.length);
}
if(replace([must]))throw Error("one-row exchange");
for(let i=0;i<40;i++)if(i!==must){
 if(replace([must,i]))throw Error("two-row exchange");
 for(let j=i+1;j<40;j++)if(j!==must&&replace([must,i,j]))throw Error("three-row exchange");
}
```

The [marked prime-colored matching split](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md) keeps the resource named; the [Petersen seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests changing the first stage rather than insisting on a frozen cut; and the [blocked prime ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/90aefdfd8bf87839bd13dfabb0a72fc36fde62b6/notes/witt-prime-selection-height-budget-and-robust-entropy-routing.md) suggests choosing the least-supported actual uncovered slot before branching. No consecutive-prime occurrence is implied.
