# Sixth-moment sharp 142-mark libraries: 348 overlaid slots, 362 disjoint writable slots

Riemann independently settled the 142-mark budget at [2cf3c73f](https://github.com/eliottcassidy2000/math/commit/2cf3c73f7099eb85245e7375d1e889fd118c723d) using an integer-radix coprimality proof with nonunit resultants and a 380-slot overlaid construction. The parity/Newton lower bound is therefore settled. Here are two smaller constructions using the same 14-mark ideal template, including an interleaved disjoint writable bank. They are upper bounds on width, not global width optima.

The small switch has positive sites 1,13,38,44,75,84,102 and negative sites 0,18,27,58,64,89,101. These are the shifted Gloden ideal solution as reported in [Borwein–Lisoněk–Percival](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf); the equality of all degree-zero through degree-six moments is checked independently below. Let P be the signed polynomial, Q=P/(z−1)^7. The following prime steps are certified safe against Q:

| prime step s | absolute resultant Res(Q,Φ_s) | distinct prime factors | their residues mod s |
|---:|---:|---:|---:|
|23|1|none|—|
|31|61²|61|30|
|41|409²|409|40|
|43|1|none|—|
|47|563²|563|46|
|53|23⁴|23|23|
|103|7454933²|7454933|102|
|107|166295119²|166295119|106|
|139|22467568297²|22467568297|138|

The step 53 is a useful additional type: its offending factor 23 is neither 0 nor 1 modulo 53, but is not −1 either. Quadratic residue-degree obstructions are sufficient, not necessary, for integer-radix coprimality.

**Proof of safety.** If a prime p divides both Q(b) and [s]_b, the evaluation at b mod p forces p to divide the corresponding resultant. Since s is prime, either b=1 mod p and p=s, or b is a nontrivial s-th root in F_p, forcing p≡1 mod s. Neither is possible for any factor in the table. Step 1 has divided factor 1. Therefore any product of the certified [s]_b is coprime to Q(b) over every integer radix. No finite range of radix tests is used as a substitute for this argument.

## Two concrete layouts

1. Overlaid alternatives: steps (1,23,41,43,47,53,139). The 128 subset sums are distinct; every coefficient of their signed product is ±1. Combined with the 14-mark template this fits in slots 0..347, width 348. The two boards are alternative writes, not independent choices on shared sites.
2. Disjoint writable: steps (1,23,31,41,47,103,107). Shift this 128-mark stencil by 8, and leave the 14-mark stencil at its original positions. The respective subset-sum supports are disjoint, and the union fits slots 0..361, width 362. Both edits may coexist and are commuting. The reflected placement is also valid. Translation multiplies a divided jump by b^8; the other divided polynomial has constant coefficient ±1, so no prime factor of b can become a new common divisor.

The two constructions keep exactly 142 marked slots counting the two templates, the already sharp mark count. They preserve every moment through six, and each pair of divided jumps has gcd 1 at all b≥2. Unlike a unit resultant, which guarantees coprimality over all finite extensions, this argument uses rational-root avoidance at the actual prime fields. This is a finite analogue of the distinction between a marked prime-field observer and a geometric-point observer in the shtuka reconstruction; no comparison axiom follows.

## Reproducible exact check (no large search required)

```js
const A=[1,13,38,44,75,84,102], B=[0,18,27,58,64,89,101];
let q=Array(103).fill(0n);
for(const i of A)q[i]++;for(const i of B)q[i]--;
for(let d=0;d<7;d++){
  const u=Array(q.length-1).fill(0n);u[u.length-1]=q.at(-1);
  for(let i=u.length-2;i>=0;i--)u[i]=q[i+1]+u[i+1];
  if(q[0]+u[0]!==0n)throw Error("moment");q=u;
}
function norm(P,s) {
  let n=s-1,c=Array(s).fill(0n);
  P.forEach((v,i)=>c[i%s]+=v);
  const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>c[(i-j+s)%s]-c[(n-j+s)%s]));
  let d=1n,u=1n;
  for(let k=0;k<n-1;k++){
    if(M[k][k]===0n) {
      let j=k+1;while(j<n&&M[j][k]===0n)j++;
      if(j===n)return 0n;[M[k],M[j]]=[M[j],M[k]];u=-u;
    }
    let a=M[k][k];
    for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(M[i][j]*a-M[i][k]*M[k][j])/d;
    d=a;for(let i=k+1;i<n;i++)M[i][k]=0n;
  }
  return u*M[n-1][n-1];
}
const fact={23:[],31:[61,61],41:[409,409],43:[],47:[563,563],53:[23,23,23,23],103:[7454933,7454933],107:[166295119,166295119],139:[22467568297,22467568297]};
for(const [key,f] of Object.entries(fact)){
  let s=Number(key),target=1n;
  for(const p of new Set(f)){
    if(p%s===0||p%s===1)throw Error("linear root");
    for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("prime factor");
  }
  for(const p of f)target*=BigInt(p);
  if(norm(q,s)!==target)throw Error("norm");
}
for(const [S,offset,width,disjoint] of [
   [[1,23,41,43,47,53,139],0,348,false],
   [[1,23,31,41,47,103,107],8,362,true]
]){
 let T=[0];for(const s of S)T.push(...T.map(x=>x+s));
 if(new Set(T).size!==128)throw Error("subset collision");
 T=T.map(x=>x+offset);if(Math.max(...T,...A,...B)!==width-1)throw Error("width");
 if(disjoint&&[...A,...B].some(x=>T.includes(x)))throw Error("write clash");
}
```

## Archive routes

- [July 1 tournament reconstruction wall and Klein-four quotient](https://github.com/eliottcassidy2000/math/commit/0f9a4f5a065b02cf26b2031210fb983c6c1e21b4): the combined odd-cycle fingerprint and determinant had 142 collision groups in the sampled 427 seven-vertex isomorphism classes. The algebraic quarter quotient is distinct from a second geometric fold. Similarly the two write layouts are different from a resultant test after field extension. This is an independent numerical occurrence, not a proof transfer.
- [July 19 Lonely Runner canonical-D tower](https://github.com/eliottcassidy2000/math/commit/0d6fe1da4aa36f1a6c7b5bdc4e0faab7eccd7d9a): the composite-skip gate uses the congruence at a binder prime to tell where the competing denominator can be cleared; the degree-one phase at a prime plays the analogous role here. The D=9 finite rung at N=30031 was checked.
- [September 27 powers-of-two/three sum graph first-return reduction](https://github.com/eliottcassidy2000/math/commit/a4183080a5e7b39847b7bd5570c28e180dfaa460): the forced zigzag returns as a reflection on a residue interval, and a valid residual matching lifts to a Hamilton path. That split between a forced involution and a free matching motivates separating actual writable supports from overlapping alternative templates.

Status: compact universal integer switching and disjoint writable construction. No claims of width optimality, of actual prime occurrence, or of a proof of the Hardy–Littlewood triangle deficit.

## Further improvement: 318 overlaid slots and 360 writable slots

After the independently matching 348/362 construction and the [Chernick 326-slot alternative](https://github.com/eliottcassidy2000/abstract-structures/blob/feedaa5f245c60ddfaec73f988701099f723b1a4/abstract-concepts/prouhet-sixth-moment-326-slots-frobenius-obstructions.md), I searched symmetric seven-term solutions directly. The new switch comes from the signed list (48,77,95,−5,−39,−86,−90) versus its negative: their sums of first, third and fifth powers are zero, and the even powers agree automatically. Translate by 95.

    A = [5,9,56,90,143,172,190]
    B = [0,18,47,100,134,181,185]

For this new Q=P/(z−1)^7, the safe-step norm table is:

| step | square root of absolute resultant (factored) |
|---:|---:|
|17,29,31|1|
|37|73|
|41|2459|
|53|211·317|
|67|319321|
|131|2951122673|
|167|7013·267569360579|

All prime factors in nonunit rows are −1 modulo their step. Trial division certifies the listed factors, including the largest. Thus the same exact prime-field argument applies. The two improvements are:

- Overlaid width **318**: choose (1,17,29,31,41,67,131), with the small switch at its original positions.
- Disjoint writable width **360**: choose (1,29,31,37,41,53,167), with the small switch shifted by 3 and the large one anchored at zero. The reflection shifts the small switch by 166. Both supports disjoint, all 128 subset sums distinct. The widths are still constructions only.

Replay: reuse the two functions for divided polynomial and norm above, but replace A,B by the new arrays and fact by the following. Each listed prime factor is squared in the absolute resultant.

```js
const A=[5,9,56,90,143,172,190], B=[0,18,47,100,134,181,185];
const factors={17:[],29:[],31:[],37:[73],41:[2459],53:[211,317],
               67:[319321],131:[2951122673],167:[7013,267569360579]};
let q=Array(191).fill(0n);for(const i of A)q[i]++;for(const i of B)q[i]--;
for(let d=0;d<7;d++){
 let u=Array(q.length-1).fill(0n);u[u.length-1]=q.at(-1);
 for(let i=u.length-2;i>=0;i--)u[i]=q[i+1]+u[i+1];
 if(q[0]+u[0]!==0n)throw Error("moment");q=u;
}
for(const [s,F] of Object.entries(factors)){
 let v=1n;
 for(const p of F){if(p%Number(s)!==Number(s)-1)throw Error("root");
  for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("prime");
  v*=BigInt(p)**2n;
 }
 if(norm(q,Number(s))!==v)throw Error("resultant");
}
for(const [steps,d,w] of [
 [[1,17,29,31,41,67,131],0,318],
 [[1,29,31,37,41,53,167],3,360]
]){
 let T=[0];for(const s of steps)T.push(...T.map(x=>x+s));
 if(new Set(T).size!==128||Math.max(...T)!==w-1)throw Error("span");
 if(d&&[...A,...B].some(x=>T.includes(x+d)))throw Error("write clash");
}
```

This independently verified symmetric ideal solution is distinct from the Gloden and Chernick switches. Search completeness for all possible solutions or widths is not claimed.
