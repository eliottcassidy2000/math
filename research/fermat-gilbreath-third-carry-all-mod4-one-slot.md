# One third-carry slot changes on consecutive primes with all mod-4 marks fixed

At height 15, two genuine windows of 17 consecutive primes have the same span, 306, and agree on the residue modulo 4 at **every named site**. Their signed linear term and each of the valuation-zero, valuation-one and valuation-two folds agree separately modulo 32. The uppermost layer differs at exactly one of its nine named slots, and the integer half-gap apices are **1 and 17**.

```
10047161 10047179 10047203 10047229 10047241 10047269 10047277 10047319 10047329 10047347 10047397 10047403 10047421 10047431 10047437 10047463 10047467
10642301 10642363 10642367 10642369 10642381 10642397 10642417 10642439 10642469 10642483 10642501 10642519 10642529 10642547 10642573 10642591 10642607
```

The [preceding third-carry witness](https://github.com/eliottcassidy2000/abstract-structures/blob/505c6e8c09a508d5720e4ab33b5a24656050d525/abstract-concepts/gilbreath-actual-primes-third-carry-layer-mod-32.md) is shorter (span 168) but agrees at only 16 of its 17 sites modulo 4, and changes three top-fold parities. The new pair agrees at all 17 sites modulo 4, not modulo 8 or 32. This is an interior obstruction, not a counterexample at Gilbreath's left wall.

## Exact marked calculation

Write D for the right-minus-left difference before taking an absolute value, and u=max(0,−D). The equality |D|=D+2u expands the apex as its purely linear signed difference plus the sum of propagated 2u terms. At row t of **folds** (the first absolute difference row is t=0), column i has signed propagation coefficient (−1)^(w−i) binom(w,i), with w=14−t. The carry layer is the valuation of that binomial, equivalently its number of binary carries by [Kummer's criterion](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node2.html).

Writing L for the linear term and V_j for the integer total from valuation j gives:
```
                  L       V0      V1      V2      V3    apex
10047161     -10159   151024  -77704  -53272   -9888       1
10642301      40145     1840     600   18792  -61360      17

                   L      V0      V1      V2      V3     (mod 32)
10047161          17      16      24       8       0
10642301          17      16      24       8      16
```
In row-major order the top parity words are `000000110` and `000000010`. Only slot (t,i)=(6,3) changes; its coefficient is (−1)^5 binom(8,3)=−56, so a parity flip there contributes 16 modulo 32.

## Independent witness replay

```js
const windows = [[10047161,10047179,10047203,10047229,10047241,10047269,10047277,10047319,10047329,10047347,10047397,10047403,10047421,10047431,10047437,10047463,10047467],[10642301,10642363,10642367,10642369,10642381,10642397,10642417,10642439,10642469,10642483,10642501,10642519,10642529,10642547,10642573,10642591,10642607]];
const C=[[1]];
for(let j=1;j<=16;j++) C.push([1,...Array.from({length:j-1},(_,i)=>C[j-1][i]+C[j-1][i+1]),1]);
function prime(x){ if(x<2 || (!(x%2)&&x!==2)) return false;
  for(let d=3;d*d<=x;d+=2) if(!(x%d)) return false; return true;
}
function ledger(P){
  const Q=[]; for(let p=P[0];p<=P.at(-1);p+=2) if(prime(p)) Q.push(p);
  if(Q.join()!==P.join()) throw Error("consecutive");
  const L=C[16].reduce((s,c,i)=>s+(i%2?-1:1)*c*(P[i]-P[0])/2,0);
  let row=P.slice(1).map((p,i)=>(p-P[i])/2), mask="", V=[0,0,0,0];
  for(let w=14;w>=0;w--) row=row.slice(1).map((x,i)=>{
    const d=x-row[i], c=C[w][i], j=31-Math.clz32(c&-c), u=Math.max(0,-d);
    V[j]+=2*u*c*((w-i)%2?-1:1);
    if(j===3) mask+=u&1;
    return Math.abs(d);
  });
  if(L+V.reduce((a,b)=>a+b,0)!==row[0]) throw Error("ledger");
  return {L,V,mod32:[L,...V].map(x=>x&31),mask,apex:row[0]};
}
if(windows[0].some((p,i)=>(p-windows[1][i])%4)) throw Error("marks");
console.log(windows.map(ledger));
```

Discovery search: sieved all 1,270,606 odd primes below 20 million, took each complete 17-prime window of span at most 512, and grouped by span, all 17 mod-4 marks, and four separate lower-ledger residues. It found this pair with opposite top bits. This is a bounded search receipt, not a claim of global minimality or freedom to prescribe arbitrary prime-gap registers.
