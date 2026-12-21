# The ten-way additive guard ceiling is exactly 53

The [free-root lower bound](https://github.com/eliottcassidy2000/math/blob/81d9f1dff9a38c1558cf77a80d77b6dee69af86a/research/euclid-gilbreath-ten-way-sharp-free-guard-ceiling53.md) rules out ceiling 47 even without additive root constraints. The table below attains **53 with additive roots**, using all eleven primes 13 through 53. Thus 53 is sharp. It improves the [ceiling 59 for paired one-coordinate switches](https://github.com/eliottcassidy2000/math/blob/6b9c299e88ad77ec51e595e8d588a3a24a1e9ab5/research/euclid-gilbreath-ten-way-additive-paired-guard-ceiling59.md). In particular mixing phase roles is essential to attain 53 under this comparison; it is no longer enough to pair the moving sites one coordinate at a time, using only constants for exterior holes.

The displayed residues are in address order 0,1,2,3,4,8,9,10,11,12. The affine condition has two parts: r3=r1+r2−r0 on the product square, and r_(i+8)−r_i is independent of i, all modulo the current prime. The phase at address 4 need not be constrained by the square; it is the independent bypass coordinate.

## Literal verification and prime interpretation

```js
const P=[13,17,19,23,29,31,37,41,43,47,53];
const R=[
  [
    10,
    10,
    10,
    10,
    10,
    10,
    10,
    10,
    10,
    10
  ],
  [
    5,
    8,
    5,
    8,
    5,
    5,
    8,
    5,
    8,
    5
  ],
  [
    2,
    2,
    2,
    2,
    12,
    2,
    2,
    2,
    2,
    12
  ],
  [
    12,
    12,
    12,
    12,
    9,
    12,
    12,
    12,
    12,
    9
  ],
  [
    24,
    27,
    24,
    27,
    6,
    24,
    27,
    24,
    27,
    6
  ],
  [
    30,
    30,
    26,
    26,
    1,
    30,
    30,
    26,
    26,
    1
  ],
  [
    27,
    27,
    27,
    27,
    27,
    26,
    26,
    26,
    26,
    26
  ],
  [
    24,
    24,
    24,
    24,
    24,
    12,
    12,
    12,
    12,
    12
  ],
  [
    26,
    40,
    26,
    40,
    9,
    26,
    40,
    26,
    40,
    9
  ],
  [
    19,
    19,
    19,
    19,
    19,
    6,
    6,
    6,
    6,
    6
  ],
  [
    23,
    23,
    23,
    23,
    3,
    23,
    23,
    23,
    23,
    3
  ]
];
const hist=["849291324","269493324"],core=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"],cc=[3,1,4,2,0],T=[];
for(let h=0;h<2;h++)for(let i=0;i<5;i++){
 let s=0;T.push([8*h+cc[i],[0,...Array.from("2163"+hist[h]+core[i],g=>s+=2*+g)]]);
}
T.sort((a,b)=>a[0]-b[0]);
for(let k=0;k<P.length;k++){
 let p=P[k],r=R[k];
 if((r[3]+r[0]-r[1]-r[2])%p)throw Error("square");
 for(let i=1;i<5;i++)if((r[i+5]-r[i]-r[5]+r[0])%p)throw Error("history");
}
for(let j=0;j<10;j++)for(let x=0;x<=184;x+=2){
 const ok=[3,5,7,11].every(p=>(958+x)%p)&&P.every((p,k)=>(R[k][j]+x)%p);
 if(ok!==T[j][1].includes(x))throw Error("guard "+j+":"+x);
}
```

The 35-site envelope is admissible at all primes, so at every other prime up to 270 choose one common phase avoiding it. Together with the displayed table, CRT gives additive base and shift residues on the ten-address subset of the four-dimensional cube. Choose large shifts congruent to those residues so the blocks are disjoint. The ten blocks retain 270 forms and all of them are nonzero at the primes in the modulus. Any other prime is larger than the count of forms. As before, Dickson would yield simultaneous realization; the CRT proof establishes no actual prime occurrence.

## Eleven guards are necessary at the sharp ceiling

The free-root calculation leaves only seven possible deletions, because 23,29,47,53 are compulsory even there. For the seven potentially deletable primes, just one phase projection suffices to rule out the corresponding additive lift:

| Omitted guard prime | Prime whose admissible phase projection has no affine grid |
|---:|---:|
| 13 | 17 |
| 17 | 43 |
| 19 | 17 |
| 31 | 17 |
| 37 | 17 |
| 41 | 17 |
| 43 | 17 |

At the test prime, compute separately for each branch the residues compatible with guarding all its holes using the remaining menu. This is weaker than requiring the other prime grids to be affine and therefore gives a valid impossibility certificate. For each branch, compute all cover masks from primes other than the test prime. Convert their set into a superset lookup by deleting one bit at a time. A test residue is available exactly if its uncovered-mask complement has a completion. The ten resulting residue domains admit no affine grid for the indicated test prime. The check below can be appended to the literal verifier above.

```js
const V=Array.from({length:93},(_,i)=>2*i).filter(x=>[3,5,7,11].every(p=>(958+x)%p));
function domain(L,drop,test){
 let H=V.filter(x=>!L.includes(x)),F=(1<<H.length)-1;
 function masks(p){
  let A=[];for(let r=0;r<p;r++)if(L.every(x=>(r+x)%p)){
   let m=0;for(let i=0;i<H.length;i++)if((r+H[i])%p===0)m|=1<<i;A.push([r,m]);
  }return A;
 }
 let C=new Set([0]);
 for(let p of P)if(p!==drop&&p!==test){
  let D=new Set(),M=new Set(masks(p).map(x=>x[1]));
  for(let a of C)for(let b of M)D.add(a|b);C=D;
 }
 let hit=new Uint8Array(F+1);for(let x of C)hit[x]=1;
 for(let b=1;b<=F;b<<=1)for(let x=0;x<=F;x++)if(!(x&b))hit[x]|=hit[x|b];
 return new Set(masks(test).filter(([,m])=>hit[F^m]).map(([r])=>r));
}
function lift(drop,p){
 let A=T.map(([,L])=>domain(L,drop,p));
 for(let a of A[0])for(let b of A[1])for(let c of A[2]){
  let d=(b+c-a+p)%p;if(!A[3].has(d))continue;
  for(let e of A[4])for(let h of A[5]){
   let v=[a,b,c,d,e];if(v.every((r,j)=>A[j+5].has((r+h-a+p)%p)))return v;
  }
 }
 return null;
}
for(let [drop,p] of [[13,17],[17,43],[19,17],[31,17],[37,17],[41,17],[43,17]]){
 if(lift(drop,p)!==null)throw Error("avoidable guard "+drop);
}
```

Thus the exact optimum at ceiling 53 is **eleven** guards with additive roots, versus ten with free roots.
