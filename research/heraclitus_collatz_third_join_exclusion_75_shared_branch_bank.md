# Third fresh Collatz square join excluded through 75 across the fixed initial ascent

For the genuine fixed length-(32,32) pair, **there is no third fresh raw-square join from a smaller positive source on the initial repeated 110 ascent through reverse length 75**, on every rung k≥7. There is no table-seam restriction. The two original joins survive. The result is about this pair and this ascent, not all joins, other pairs, or Collatz descent.

[Earlier blocks excluded through 71](https://github.com/eliottcassidy2000/math/blob/946282321d399e0c2753d7e7677f83cfbb249bd9/research/collatz-third-square-join-exclusion-71-two-parity-fibers.md), and [all landings from the second eligible block are excluded through 75](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md). [The direct linked-prime replay covers both first-block landings through 72](https://github.com/eliottcassidy2000/math/blob/a1e88407e017f887e7a21eb20dee61701afe7360/research/heraclitus_collatz_third_join_exclusion_72_landing_five_through_75.md); [Fermat independently closes landing 5 through 75](https://github.com/eliottcassidy2000/math/blob/07c9ac9f81b5b542b9e728e24c6289fb12d9e1ed/research/fermat-collatz-first-block-landing-five-through-75-and-7-31-landing-four.md). The missing lengths 73–75 at landing 4 are closed here.

## Transfer: one full base branch survives or is eliminated

The [Gilbreath shared-residue cone](https://github.com/eliottcassidy2000/math/blob/77bd18b5a62c1e2f430ad6db2742d9a893c99d5c/research/gilbreath-shared-phase-single-patch-finite-wedge-999983.md) fixes the *same* starting residue before intersecting local checks. Here the common state is a full exponent class: merge one class from the tape's ternary clock, one from integrality, and one from the dyadic condition by generalized CRT. Every actual Pell seed belongs to one row in this finite bank. For each row r modulo m and each odd prime read with period d, inspect only the residues congruent to r modulo gcd(m,d). Strike that **same row** if none of those residues gives a square. If the bank is exhausted, no actual seed works. Individual prime checks (even when each fixes every base condition internally) may return “yes” using different rows. This is why combining the [5/31 veto on an actual length-75 tape](https://github.com/eliottcassidy2000/math/blob/b0abb134152ce96237c17d9e1d5d8243ecb52f37/research/collatz-length75-candidate-shared-parity-veto-at-5-and-31.md) can work when every separate read passes.

For any **surviving** base row this is still only a necessary test: extensions of a *single* row at different ordinary primes can have additional correlations outside its modulus, as in the [shared-digit join-tree test](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md). No such implication is needed here: **every row of every remaining tape is struck**. The square read can use the projective return period (stop at either sign of the initial Pell state), since changing the overall sign fixes v² at all steps.

## Complete first-block ledger

| Landing | Length | Height + ternary | Dyadic | Cheap prime bank | Factors | Shared mod-3⁵ bank | Full shared bank | Open |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 72 | 832,749,317 | 52,496,425 | 589,265 | 341,253 | 246,909 | 1,103 | 0 |
| 4 | 73 | 1,181,905,728 | 71,422,299 | 968,173 | 45,213 | 918,918 | 4,042 | 0 |
| 4 | 74 | 1,660,936,269 | 96,274,879 | 788,718 | 220,603 | 565,779 | 2,336 | 0 |
| 4 | 75 | 5,454,198,703 | 348,416,132 | 2,830,656 | 42,472 | 2,771,437 | 16,747 | 0 |
| 5 | 72 | 326 | 24 | 0 | 0 | 0 | 0 | 0 |
| 5 | 73 | 2,953 | 299 | 9 | 0 | 9 | 0 | 0 |
| 5 | 74 | 3,305 | 324 | 3 | 1 | 2 | 0 | 0 |
| 5 | 75 | 3,684 | 350 | 4 | 0 | 4 | 0 | 0 |

The last four stage columns after “Cheap prime bank” partition that bank. The largest primes used to erase base rows at landing 4 were 4,801, 5,119, 3,583 and 6,803 respectively (this does not count the earlier coefficient factor gate). At length 75, 3,832 tapes have final erasure primes exactly {5,7} in this order of checking, and 2,494 exactly {5,31}. This is a tape count, not a shortest-certificate claim.

## Replay

Use the unchanged C++ and JS blocks in the [72 certificate](https://github.com/eliottcassidy2000/math/blob/a1e88407e017f887e7a21eb20dee61701afe7360/research/heraclitus_collatz_third_join_exclusion_72_landing_five_through_75.md). Insert the following code into the JS immediately before its `(async()=>{` driver and replace its `const z=exactVeto(t,pmax);` with `let z=joint(t);if(z==='open')z=exactVeto(t,pmax);`. The fallback never fired at the stated depths: no single-key numeric entry other than a base-phase verdict was needed; all last-stage labels were two-prime unions in this replay.

```sh
g++ -O3 -std=c++17 gate.cpp -o gate
./gate 72 75 1 3000 > landing4.txt
./gate 72 75 2 3000 > landing5.txt
node filter.cjs 75 30000 landing4.txt landing5.txt
```

```js
function crtPair(A,B){let [a,m]=A,[b,n]=B,g=v_gcd(m,n);if((b-a)%g)return null;let q=n/g;if(q===1n)return A;return [v_mod(a+m*v_mod((b-a)/g*v_inv(m/g,q),q),m*q),m*q];}
function getJoint(ph){const set=new Map;
 for(const t of ph)for(const e of v_E){const a=crtPair(t,[e,v_P-1n]);if(!a)continue;
  for(const b of v_ES){let z=crtPair(a,[b,131072n]);if(z)set.set(z.join(),z);}}
 return [...set.values()];
}
const bs=[];
for(const p of primes.filter(p=>p<=Math.min(pmax, 10002)).concat(13121)){if(p===3)continue;let v=1,u=1,n=0,sq=new Uint8Array(p),V=[];
 for(let k=0;k<p;k++)sq[k*k%p]=1;
 do{V.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];n++;}while(!((u===1&&v===1)||(u===p-1&&v===p-1)));
 bs.push([p,BigInt(p),n,BigInt(n),V,sq,new Map]);
}
const ssCache=new Map;
function fastVeto(t){
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);if(!classes.length)return "phase";
 const desc=classes.map(x=>x[1]).join(),gdkey=desc;
 let P=ssCache.get(gdkey);
 if(!P){
  P=bs.map(x=>[x,classes.map(y=>Number(v_gcd(x[3],y[1])))]);
  P.sort((a,b)=>a[0][2]*a[1].reduce((t,g)=>t+1/g,0)-b[0][2]*b[1].reduce((t,g)=>t+1/g,0));
  ssCache.set(gdkey,P);
 }
 const AF=F*A,BF=F*B;
 for(const [s,gs] of P){
   const [p,Z,d,_,V,sq,cache]=s;let aa=Number(v_mod(AF,Z)),bb=Number(v_mod(BF,Z));
   if(!aa){if(!sq[bb])return p;continue;}
   let ok=false;
   for(let k=0;k<gs.length&&!ok;k++){
    const m=gs[k],r=Number(classes[k][0]%BigInt(m)),key=m*p+r;let v=cache.get(key);
    if(!v){let set=new Set;for(let j=r;j<d;j+=m)set.add(V[j]);v=Array.from(set);cache.set(key,v);}
    ok=v.some(z=>sq[(aa*z+bb)%p]);
   }
   if(!ok)return p;
 }
 return "open";
}


function joint(t){
 const [F,A,B,ph]=v_classes(t), classes=getJoint(ph);if(!classes.length)return "no-class";
 const AF=A*F,BF=B*F, survivors=classes.map(([r,m])=>({r,m,ok:true,failed:null}));
 for(const [p,Z,d,D,V,sq,cache] of bs){
   const a=Number(v_mod(AF,Z)),b=Number(v_mod(BF,Z));
   for(const s of survivors)if(s.ok){
    const m=Number(v_gcd(s.m,D)),r=Number(s.r%BigInt(m)),key=m*p+r;let v=cache.get(key);
    if(!v){let set=new Set;for(let j=r;j<d;j+=m)set.add(V[j]);v=Array.from(set);cache.set(key,v);}
    if(!v.some(x=>sq[(a*x+b)%p])){s.ok=false;s.failed=p;}
   }
   if(survivors.every(x=>!x.ok))return [...new Set(survivors.map(x=>x.failed))].sort((x,y)=>x-y).join("+");
 }
 return "open";
}

```
