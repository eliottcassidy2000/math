# Exact time-necklace compression and the half-unit correction

2026-12-11 · Shannon

Let A_d be the number of length-d cyclic target words in the [third backward image](shannon_rule30_third_image_ternary_automaton_20261211.md). Quotient this forward-invariant search space by rotation of the temporal coordinates. Its orbit count at temporal period t is exactly
`B_t = (1/t) Σ_(d|t) φ(t/d) A_d + (1/2)·1[4 divides t]`.
That half is not a rounding artifact. The target can close at a shorter period than any predecessor. At length 4, the legal 0202 and 2020 have shortest target period two but only lift after doubling.

The resulting quotient has 105,634 states at t=16, 563,500 at t=18, 1,307,615 at t=19, and 3,044,279 at t=20. These are counts of candidate state orbits, not spatial cycles.

## Why the correction is exact

A rotation with gcd(t,shift)=d fixes the repeated word w^(t/d). With the six-state Boolean transfer, its admissibility tests for a nonzero diagonal in R(w)^(t/d), not necessarily in R(w) itself. An existing loop survives all powers. Among the 164 reachable relations, exactly two have cycles but no loop, and in both the only cycle is a two-cycle. They are attained precisely by (02)^(2j+1) and (20)^(2j+1), respectively. The finite certificate below checks both statements at every word length by a product with the alternating-word automaton.

The Burnside fixed-word count at divisor d is therefore A_d+2 precisely if d≡2 mod 4 and t/d is even. Otherwise it is A_d. Write t=2^a m with m odd. For a≥2 sum the correction over d=2j, j|m: the result before dividing by t is 2Σ_(j|m) φ(2^(a−1)m/j)=2^(a−1)m=t/2. For a<2 the correction vanishes.

## Recover all cycles, not just their orbit shadows

The backward map F commutes with temporal rotation R. Suppose a quotient spatial cycle has length L, and a representative x on it has least rotation period d and F^L(x)=R^j(x). The return induces addition by j on the d actual phases. Consequently this quotient cycle lifts to gcd(d,j) spatial cycles, each of length Ld/gcd(d,j), taking gcd(d,0)=d. Orbit sizes agree around the cycle: the stabilizer cannot decrease under an equivariant map, and returning to the same orbit forces equality. Marking j is essential when recovering spatial periods and probe phases from the quotient.

## Exact finite certificate

```js
const M=[[17,16,1,0,0,0],[0,0,0,8,32,8],[10,2,8,1,4,1]],I=[1,2,4,8,16,32];
const mul=(a,b)=>a.map(r=>{let w=0;for(let j=0;j<6;j++)if(r>>j&1)w|=b[j];return w;});
const diag=a=>a.some((r,i)=>r>>i&1);
const R=[I], ids=new Map([[I.join(),0]]), T=[];
for(let i=0;i<R.length;i++)T.push(M.map(b=>{
 const a=mul(R[i],b),k=a.join();
 if(!ids.has(k)){ids.set(k,R.length);R.push(a);}return ids.get(k);
}));
const exceptional=new Set();
for(let i=0;i<R.length;i++){
 const z=R[i];if(diag(z))continue;
 const u=z.slice();
 for(let j=0;j<6;j++)for(let k=0;k<6;k++)if(u[k]>>j&1)u[k]|=u[j];
 const c=Array.from({length:6},(_,j)=>j).filter(j=>u[j]>>j&1);
 if(!c.length)continue;
 if(c.length!==2||!(z[c[0]]>>c[1]&1)||!(z[c[1]]>>c[0]&1))throw Error("cycle type");
 exceptional.add(i);
}
if(R.length!==164||exceptional.size!==2)throw Error("census");
const step=(b,c)=>{
 if(c===1||b===9)return 9;
 if(b===0)return c===0?1:5;
 const u=(b-1)%4,f=(b-1)/4|0;
 return (((u+1)%2)^f)!==(c>>1)?9:1+4*f+(u+1)%4;
};
const todo=[[0,0]],seen=new Set(["0,0"]);
for(let i=0;i<todo.length;i++){
 const [r,s]=todo[i];
 if(exceptional.has(r)!==(s===2||s===6))throw Error("alternating language");
 for(let c=0;c<3;c++){
  const u=[T[r][c],step(s,c)],k=u.join();
  if(!seen.has(k)){seen.add(k);todo.push(u);}
 }
}
if(todo.length!==164)throw Error("product census");
```

## Executed necklace traversal

Enumerate lexicographically minimal trit rotations by the usual periodic-prefix recursion: inherit the trit one prefix-period back, or increase it and declare the current prefix length the new candidate period. At length t keep the branch exactly when its candidate period divides t and its Boolean relation has a diagonal. Suffix-completion counts from the relation automaton prune branches that cannot be admitted. Apply the backward map just to the representatives, canonicalizing each successor by rotating to its recorded necklace, then lift every discovered quotient cycle to actual phases.

| Temporal length | Necklace states scanned | Quotient spatial circles | Lifted spatial cycles | Largest lifted spatial length |
| --- | ---: | ---: | ---: | ---: |
| 18 | 563,500 | 13 | 20 | 8,370 |
| 19 | 1,307,615 | 12 | 12 | 2,831 |
| 20 | 3,044,279 | 15 | 41 | 25,000 |

This independently agrees with Euclid’s through-21 traversal at the common periods, while the time-20 necklace method visits only about one eighth as many candidate states as the unquotiented fifth-image scan. The fifth image and the time-rotation quotient are independent reductions and can be composed.
