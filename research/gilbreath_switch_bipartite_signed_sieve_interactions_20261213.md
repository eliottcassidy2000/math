# A bipartite sign criterion for hidden sieve interactions

[The erased three-switch cube](https://github.com/eliottcassidy2000/math/commit/3c891055db34e56408779bee2dde135a13ee34e7) has a nontrivial three-way singular-series factor despite carrying the same whole first-difference row at all eight corners. We give an exact graph test for the **vanishing, sign, and leading order of any local mixed log factor**, without enumerating the cube. It explains the cancellation of primes 59 and 61. It is a theorem about arithmetic weights, not an unconditional frequency statement for consecutive primes.

## The signed residue polynomial

Fix a prime, a bank of m≥1 binary switches, and optionally one face of their setting cube. For a face, fix settings outside it and count those chosen endpoints as fixed labels. Take the residue multigraph of the remaining switches: edge i joins its bit-0 and bit-1 residues. Mark every vertex already hit by a fixed label. An orientation chooses a head per edge. Write V(x) for the number of vacant residues at setting x, including isolated vacant residues. Define
```text
P(z) = sum_x (-1)^(m-|x|) z^V(x).
```
For the local singular factor the constant normalization is independent of x, so the signed face difference of its logarithm is L=sum_x (-1)^(m-|x|) log V(x), assuming each V(x)>0.

**Exact factorization.** If an edge is a loop, P=0: that bit is invisible in this wheel. In the loopless graph, let b be the number of isolated unmarked vertices. For each connected nontrivial component C:

- If C is nonbipartite its factor is 0.
- Otherwise, take its two bipartition classes. Discard a class S if it meets any fixed label. For each remaining class orient every edge **away from S**, and let σ(S) be (−1) to the number of original bit-0 settings in this forced orientation. Then
```text
P(z) = z^b product_C [ sum_{allowed color class S of C} σ(S) (z−1)^|S| ].
```

**Proof.** Expand z^V as the product over all residues of 1+(z−1) times the vacancy indicator. A set S of required vacancies must avoid the fixed labels, and it cannot contain both endpoints of an edge. If S misses both endpoints of any edge, its condition does not constrain that switch, whose two opposite signs cancel in the alternating sum. Thus the surviving sets are independent vertex covers, with all selected edges forced away from the cover. On a connected nontrivial component an independent vertex cover is exactly one bipartition class. Isolated unmarked vertices contribute 1+(z−1)=z. This proves the formula, including parallel edges.

This complements [the residue-tree legality test](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9), which asks whether the number of holes can be zero, and [the labelled switch-readout test](https://github.com/eliottcassidy2000/math/commit/01fb66b6cf3436f9792a01c692a4c4491fb3eeb9), which asks whether a bit is identifiable. Here the cover condition arises by cancellation in the *alternating* sum and does not require an unmarked tree. Also compare the [partial assignment product rule](https://github.com/eliottcassidy2000/math/commit/509e8ece96d6cceab0ca6cac125811b3e89031ee), where unconstrained bits do not carry an alternating sign.

## Exact logarithmic sign and decay order

The elementary log integral gives
```text
L(h) = sum_x (-1)^(m-|x|) log(h+V(x))
     = -integral_0^infinity exp(-ht) P(exp(-t)) dt/t .
```
Use h=0 when every corner has a vacancy; h>0 is also an abstract added vacancy baseline. Set u=1−z. In each component there are at most two terms, with coefficients ±1 times u to their exponents. After combining equal exponents, the sign on 0<u<1 is the sign of its *first* nonzero coefficient: different exponents with opposite signs cannot cross, since the smaller exponent is strictly larger in magnitude. Equal allowed side sizes cancel exactly when their orientations have opposite sign; that happens precisely when the component has an odd number of edges. A component with both colors meeting fixed labels has no term. Thus:

- the local log interaction is zero iff some component factor is identically zero (or a loop made a bit irrelevant);
- otherwise its sign is the negative of the product of the leading coefficient signs, independent of the common positive baseline;
- if P(1−u)=K u^d+O(u^(d+1)), then L(h)=−K (d−1)! h^(−d)+O(h^(−d−1)) as h→∞. Here d is the sum of the smallest surviving color-class sizes, not the number of switches. This follows by 1−exp(−t)=t+O(t²) in the integral; the exponential tail is negligible.

**Sharp contrast.** For separated active switches (one fixed-hit endpoint of each edge) d=m. For an unmarked star on m≥2 switches, d=1: the center is an admissible independent cover of size one, and the other class has size m. This realizes a high-order interaction of order h^(−1) even as m increases. Thus a general bound assuming a separate vacancy cost or denominator power for every switch would be wrong. An isolated unmarked edge has d undefined because its two orientations cancel, as each leaves exactly one hole.

## Re-read the 226-span cube

Inspecting the labelled residue graphs at primes ≤226 leaves exactly the three rows below. Each of their active components is an edge with one fixed-hit endpoint. In this case V is its minimum h_0 plus three independent unit increments in suitable phases. At order three the local interaction ratio, in all-increasing phases, is
```text
R(h_0) = (h_0+3)(h_0+1)^3 / [h_0(h_0+2)^3].
```
An odd number of reversed bit phases takes the reciprocal. This follows just by grouping the 1,3,3,1 corners with the same increment.

| Prime | Minimum vacancies | Sign of log ratio | Ratio in original phase |
|---:|---:|:---:|---:|
| 37 | 9 | + | 4000/3993 |
| 59 | 27 | + | 219520/219501 |
| 61 | 27 | − | 219501/219520 |

Thus 59 and 61 cancel for a reason visible before multiplying any fractions: *same vacancy floor, opposite phase*, not equality of absolute primes or of the entire residue histograms. The gate decides each wheel exactly; distinct nonzero wheel factors can still cancel in the total product. All larger primes read identical occupied counts at all corners because the offset span is 226.

## Replay

The graph formula and the log-sign test were independently checked against 6,144 generated residue banks, including parallel edges, with 935 nonzero cases. The polynomial is checked at z=1/2 using integer-scaled arithmetic, and the local logarithmic sign by comparing exact integer products of positive vacancy counts; the three named rational factors are also checked directly.

```js
function kernel(p,fixed,sw){
 const f=new Set(fixed.map(x=>x%p)), edges=sw.map(([x,y])=>[x%p,y%p]), N=new Map();
 if(edges.some(([a,b])=>a===b))return null;
 for(const [i,[a,b]] of edges.entries()){if(!N.has(a))N.set(a,[]);if(!N.has(b))N.set(b,[]);N.get(a).push([b,i]);N.get(b).push([a,i]);}
 const seen=new Map, C=[], b=p-new Set([...N.keys(),...f]).size;
 for(const v of N.keys()){if(seen.has(v))continue;const Q=[v], ids=new Set;seen.set(v,0);
 for(let i=0;i<Q.length;i++){const x=Q[i];for(const [y,j] of N.get(x)){ids.add(j);if(seen.has(y)){if(seen.get(x)===seen.get(y))return null;}else {seen.set(y,1-seen.get(x));Q.push(y);}}}
 const tc=new Map(), sides=[];
 for(let z=0;z<2;z++){const S=Q.filter(x=>seen.get(x)===z);if(S.some(x=>f.has(x)))continue;let sign=1;for(const j of ids)if(seen.get(edges[j][1])===z)sign=-sign;
 if(S.length%2)sign=-sign;
 tc.set(S.length,(tc.get(S.length)??0)+sign);sides.push([S.length,sign,S]);}
 const a=[...tc].filter(x=>x[1]).sort((x,y)=>x[0]-y[0]);if(!a.length)return null;C.push({a,sides});}
 return {b,C,d:C.reduce((s,{a})=>s+a[0][0],0),sgn:-Math.sign(C.reduce((s,{a})=>s*a[0][1],1))};
}
function direct(p,F,sw,h=0){let nu=[];let plus=1n,minus=1n;for(let v=0;v<1<<sw.length;v++){const z=new Set([...F,...sw.map((a,i)=>a[v>>i&1])].map(x=>x%p));const holes=p-z.size+h;nu.push(holes);let k=sw.length;for(let x=v;x;x&=x-1)k--;if(k%2)minus*=BigInt(holes);else plus*=BigInt(holes);}return {nu,s:Number(plus>minus)-Number(plus<minus),plus,minus};}

let seed=20261213;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
let cases=0,live=0;for(let ex=0;ex<6144;ex++){
 const p=[2,3,5,7,11,13][rng(6)],m=1+rng(8);const f=Array.from({length:rng(p+1)},()=>rng(p)), sw=Array.from({length:m},()=>[rng(p),rng(p)]);
 const x=kernel(p,f,sw), y=direct(p,f,sw,1+rng(12));if((x?.sgn??0)!==y.s)throw ["sign",p,f,sw,x,y];
 let z=0n;for(let v=0;v<y.nu.length;v++){let n=m;for(let a=v;a;a&=a-1)n--;const used=new Set([...f,...sw.map((e,i)=>e[v>>i&1])]).size;z+=(n%2?-1n:1n)*(1n<<BigInt(used));}
 let den=x?.b??0,g=x?1n:0n;
 if(x)for(const {a} of x.C){const s=a.at(-1)[0];den+=s;g*=a.reduce((z,[d,v])=>z+BigInt(v)*(1n<<BigInt(s-d)),0n);}
 if((g<<BigInt(p-den))!==z)throw ["polynomial",p,f,sw,x,g,z];if(x)live++;cases++;
}console.log({cases,live});
const F=[0,4,12,16,24,30,40,46,52,60,76,84,94,102,112,114,124,132,142,150,160,166,172,180,184,192,202,210,214,222,226],sw=[[6,10],[66,70],[216,220]];
const livePrimes=[];
const gcd=(x,y)=>y?gcd(y,x%y):x;
for(let p=2;p<=226;p++){if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
 const x=kernel(p,F,sw), y=direct(p,F,sw);
 if((x?.sgn??0)!==y.s)throw Error("cube sign");
 if(x){const g=gcd(y.plus,y.minus);livePrimes.push([p,x.d,x.sgn,Math.min(...y.nu),String(y.plus/g)+"/"+String(y.minus/g)]);}
}
const expected=[[37,3,1,9,"4000/3993"],[59,3,1,27,"219520/219501"],[61,3,-1,27,"219501/219520"]];
if(JSON.stringify(livePrimes)!==JSON.stringify(expected))throw Error("cube factors");
console.log(livePrimes);
```
