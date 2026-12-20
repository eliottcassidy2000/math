# The critical 3→5→7 clocks have distinct exception-read distance laws

The [critical factorial cover theorem](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md) fixes a dyadic hole row h, with the mixed primes bijecting with the q odd columns. The [complete obstinate check](https://github.com/eliottcassidy2000/math/blob/de331e40cb5f36196a67d48cd78842e243ec7328/research/shannon-riesel-obstinate-every-critical-wheel-24-80-112.md) shows no additive prime equality occurs in any of the 48, 1920, 80640 marked classes. We can classify the exact sparse congruence read banks that enforce this statement, including announced erasures.

Use the cover convention u=2^r modulo each prime; reflecting all r gives the same family as Riesel's inverse convention. An equality candidate for ordinary obstinacy is u=2^e+p for a covering prime p, and for strong signed obstinacy allow u=2^e±p. A congruence test separates that candidate from a true full-cover class when their residues at the tested prime differ. Let r mean minimum required number of separating tests (r−1 whole-test erasures). This is about the **exception check after a full cover has been specified**, not about surviving loss of a divisor guard in the exponent-cover itself.

The sharp minimum bank sizes, with number of minimizing banks in parentheses, are:
```
period  model       r=1    r=2    r=3    r=4    r=5    r=6
24      ordinary    2(1)   4(1)   --     --     --     --
24      signed      2(1)   --     --     --     --     --
80      ordinary    2(3)   4(18)  5(6)   6(1)   --     --
80      signed      2(3)   4(3)   --     --     --     --
112     ordinary    2(6)   3(2)   5(17)  6(2)   8(4)   10(2)
112     signed      2(6)   3(2)   5(4)   7(6)   9(1)   --
```
Here -- is impossible even using the whole wheel. In the ordinary model the full-bank distances for the three wheels are exactly 2,4,6 (q−1 in these instances), whereas signed distances are 1,2,5. No extrapolation to further q is claimed. At 112, one whole-test erasure is already tolerated by either triple {257,5153,54410972897} or {15790321,5153,54410972897}, even on the signed side; four tests are needed at 24 and 80 for the ordinary version.

## Quotient by maximum matchable masks

It is unnecessary to enumerate the 80,640 covers for every equality. Fix the candidate p,e,sign and the dyadic hole row h. Compute each candidate residue's discrete log if it exists. A dyadic guard can match exactly when this phase is the sibling row (h+d/2) mod d. A mixed guard can match exactly when its log has the same dyadic residue as h. Matching several compatible mixed guards is possible precisely if their odd residues are distinct; the partial column assignment then extends to a permutation. Thus every possible set of agreeing tests is contained in a mask obtained by keeping all agreeing dyadic guards and selecting one compatible mixed guard from each nonempty odd column group. Conversely every such maximal mask is attainable. Retain only inclusion-maximal masks across all p,e,sign,h. A bank B has distance at least r iff |B minus M|≥r for every retained mask M.

This is a marked Hall-type matching compression: the permutation requirement is not approximated by independent log availability. The entire ordinary catalog compresses to 7,23,43 maximal agreement masks at periods 24,80,112, while the signed catalogs have 4,9,42. The actual comparison is carried across axes with a shared h.

## Exact replay

Uses the explicitly factored prime/order lists from the preceding complete-check paper (the replay needs only small exponent modular powers, with BigInt for the largest primes).

```js
const result=(()=>{
const Banks={24:[[3,2],[7,3],[5,4],[17,8],[13,12],[241,24]],80:[[3,2],[5,4],[31,5],[17,8],[11,10],[257,16],[41,20],[61681,40],[4278255361,80]],112:[[3,2],[5,4],[127,7],[17,8],[43,14],[257,16],[29,28],[113,28],[15790321,56],[5153,112],[54410972897,112]]},pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
let out=[];for(const [key,bank] of Object.entries(Banks)){const N=+key;let q=N;while(!(q%2))q/=2;const two=N/q,P=bank.map(x=>BigInt(x[0])),D=bank.map(x=>x[1]),n=P.length,all=(1<<n)-1,logs=P.map((p,j)=>{let m=new Map,x=1n;for(let e=0;e<D[j];e++){m.set(x,e);x=x*2n%p;}return m;});
 const powers=P.map(p=>{let a=[],x=1n;for(let e=0;e<N;e++){a.push(x);x=x*2n%p;}return a;});
 function maxMatches(signed){let M=new Set;for(let p of P)for(let e=0;e<N;e++)for(let s of signed?[1n,-1n]:[1n]){
  const phases=P.map((r,i)=>logs[i].get((powers[i][e]+s*p%r+r)%r));
  for(let h=0;h<two;h++){let pure=0,cols=Array.from({length:q},()=>[]);
   for(let i=0;i<n;i++){let d=D[i],r=phases[i];if(r===undefined)continue;
    if(d%q!==0){if(r===(h+d/2)%d)pure|=1<<i;}
    else if(r%(d/q)===h%(d/q))cols[r%q].push(i);
   }
   let a=[pure];for(const col of cols)if(col.length)a=a.flatMap(m=>col.map(i=>m|(1<<i)));
   for(const m of a)M.add(m);
  }
 }return [...M].filter(m=>![...M].some(z=>m!==z&&(m&z)===m));}
 for(let s of [false,true]){let M=maxMatches(s),best=[];for(let r=1;r<=6;r++){let min=n+1,w=[];for(let b=1;b<=all;b++)if(pop(b)<=min&&M.every(m=>pop(b&~m)>=r)){let z=pop(b);if(z<min){min=z;w=[];}w.push(b);}best.push({r,min:min===n+1?null:min,sets:w.map(m=>bank.filter((_,i)=>m>>i&1).map(x=>x[0]))});}
 const delta=Math.min(...M.map(m=>n-pop(m)));out.push({N,signed:s,maximalMasks:M.length,delta,best});}
}
return out;})();
const want=[
 [24,false,7,2,"2,4,,,,"],
 [24,true,4,1,"2,,,,,"],
 [80,false,23,4,"2,4,5,6,,"],
 [80,true,9,2,"2,4,,,,"],
 [112,false,43,6,"2,3,5,6,8,10"],
 [112,true,42,5,"2,3,5,7,9,"]
];
for(let i=0;i<result.length;i++){const z=result[i],w=want[i];
 if(z.N!==w[0]||z.signed!==w[1]||z.maximalMasks!==w[2]||z.delta!==w[3]||
 String(z.best.map(a=>a.min))!==w[4])throw Error("frontier");
}
```

This extends the [unique four-prime exception-bank/tower observation](https://github.com/eliottcassidy2000/math/blob/68d93d7f60b9085eee3c0f84e54288273c4ba8f5/research/riesel-obstinate-24-wheel-exception-bank-tower-holes.md), the factorial odd-column geometry, and the Gilbreath double-hit repair ledger. The stronger modern prime-order classes genuinely improve this local fault distance, rather than merely changing the number of covers. This does not prove Riesel minimality or an arithmetic height inequality.
