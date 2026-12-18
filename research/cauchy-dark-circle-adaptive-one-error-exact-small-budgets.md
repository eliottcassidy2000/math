# Exact adaptive one-error pair budgets through nine unresolved labels

The [cycle-first decoder](https://github.com/eliottcassidy2000/math/blob/5c5eb4367570c1458cdd7d672e6fab995a670561/research/cauchy-dark-circle-adaptive-single-fault-cycle-syndrome.md) is not always globally optimal. With a clean anchor, one wrong extra pair read, and no pair reread, the exact adaptive budgets for r=4,…,9 unresolved labels are **6, 7, 9, 10, 11, 12**, respectively. In particular six total marks need at most seven extra reads and this is sharp in the worst case; if one of the five nonanchor marks is antipodal, only six are needed. The [nonadaptive noisy bank](https://github.com/eliottcassidy2000/math/blob/6d26d60d99cf33948dc2faf813a2f91b5b671fe6/research/dark-circle-anchor-fixed-pair-read-errors-optimal-cycle-powers.md) uses ten extra reads at six total marks.

**Reduction.** A nonantipodal label has a side bit; each named pair gives the xor of its endpoint bits. Reflection fixes one arbitrary bit at zero, leaving 2^(r−1) hypotheses. Generic distinct anchor distances realize all hypotheses with distinct points, so lower bounds on this parity problem are physical. Even nongeneric valid anchor distances work for the upper bound: same-side and opposite-side distances are different for any two labels whose distances are strictly between zero and half a turn. An out-of-alphabet read can be rounded to either valid answer without adding to the number of wrong answers.

**Exact replay.** The state consists of sets A and B of hypotheses compatible with zero or one lies, and the list of already used pairs. Answer v to a pair with matching set Q updates the hypotheses to (A∩Q, (B∩Q)∪(A∖Q)). Both branches must be solvable after a selected pair. A state can stop when there is at most one hypothesis. Prune a depth d state if |A|(d+1)+|B|>2^d: padding a shorter strategy to depth d, each A hypothesis requires its own disjoint no-lie and one-lie transcripts, and a B hypothesis has one error-free transcript. At the root this bound is sharp for all six rows; the following exhaustive recursion verifies achievability with distinct pairs. This is a finite proof of the optimal budgets, not a closed construction for arbitrary r.

```js
function optimum(r){
  const m=1<<(r-1), all=(1n<<BigInt(m))-1n, E=[];
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
    let p=0n;for(let s=0;s<m;s++)if(((s>>i)^(s>>j))&1)p|=1n<<BigInt(s);
    E.push([p,all^p,1n<<BigInt(E.length)]);
  }
  const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n}, M=new Map();
  function test(a,b,u,d){
    const c=a|b;if((c&(c-1n))===0n)return true;
    if(!d||pop(a)*(d+1)+pop(b)>2**d)return false;
    const key=d+"/"+u+"/"+a+"/"+b;
    if(M.has(key))return M.get(key);
    for(const [p,q,e] of E)if(!(u&e)){
      if(test(a&q,(b&q)|(a&p),u|e,d-1)&&test(a&p,(b&p)|(a&q),u|e,d-1)){
        M.set(key,true);return true;
      }
    }
    M.set(key,false);return false;
  }
  for(let d=0;d<=r+Math.ceil(Math.log2(r));d++)if(test(all,0n,0n,d))return d;
}
const expected = [6,7,9,10,11,12];
for(let r=4;r<=9;r++){
  const got=optimum(r);
  if(got!==expected[r-4])throw Error([r,got]);
  console.log(r,got);
}
```
