# Unknown wild hyperplanes: exact adaptive cost and a finite-geometric fixed bank

A hidden rank-(m−1) direct summand L of R^m, R=Z/p^E, is the kernel of a primitive functional a, unique up to units. The query at a primitive x reports v_p(a(x)), capped at E. This is the one-output case of the ordered-mark group quotient probe. Unlike the [fixed-chart budget](https://github.com/eliottcassidy2000/math/commit/3f8463f7fc4b3a93c2b43a832852b5aa2a8031e9), no transverse coordinate or initial reduction is promised.

**For every m≥2, prime p and E≥1, the exact unrestricted adaptive budget is**
```
1+(m-1)E(p-1).
```
Thus discarding the known coordinate chart costs exactly **one** additional query. Fixed budgets behave differently: for p=2,E=2 the exact fixed budget is the smallest set S of nonzero binary directions whose intersection with every linear hyperplane spans that hyperplane. For m=3,4,5, the numbers are 6,9,13, versus adaptive 5,7,9.

## Adaptive chart selection

For the lower bound, the strategy's first primitive query may be taken as e_1 by a basis change. The adversary returns 0 (unit evaluation). In that branch e_1 is transverse, but the first answer places no constraint whatsoever on the m−1 ratios a(e_i)/a(e_1) in R. The cyclotomic lower bound in the fixed chart now needs E(m−1)(p−1) further queries. Every global query restricts to a fixed-chart query; if x has nonprimitive horizontal part its depth is constant.

For the upper bound read basis vectors until the first unit, say at j. Normalize a(e_j)=1. Each preceding evaluation has digit zero already known, while each of the later evaluations is entirely unknown. To read one digit with previously known prefix, probe e_i−c e_j, with c running through p−1 of the p extensions of that prefix. Depth at least the next level recognizes the matching extension; after p−1 failures infer the remaining extension. These vectors are primitive. The total is at most
```
j + (p-1)[(E-1)(j-1)+E(m-j)]
 = 1 + E(p-1)(m-1) - (p-2)(j-1).
```
Indeed the early no-unit tests pay for themselves by saving later digit readings.

## Fixed binary depth two is a finite-geometric problem

A bank provides the projected directions S. For each base hyperplane H≤F_2^m, only probes with reductions in H can distinguish its lifts. For two lifts, normalize by the same transverse coordinate. The difference of their functionals, divided by 2, restricts to a linear form on H. Distinct normalized lifts give distinct forms on H, and every form occurs. On a probe reducing to y∈H, the depth among {1,2} distinguishes the two lifts exactly when this difference form at y is nonzero. Consequently S∩H must span H, and this is sufficient on the fiber for *any* lifts of the selected directions. It also distinguishes the base hyperplanes, because the directions at depth≥1 span the base hyperplane.

Equivalently S hits every affine codimension-two flat not through zero: write the flat as H minus a linear hyperplane of H. In binary notation the same flats are supports of simultaneous evaluations a(y)=b(y)=1 for a,b independent, so the associated binary linear code consisting of evaluations on S has intersecting supports of all two nonzero distinct codewords. A simple deterministic bank is all directions of weight 1 or 2: the weight-one directions on zero coordinates of a, along with all pairs between one coordinates of a, span its kernel. Random banks give a linear upper bound: for k independent nonzero directions the chance of missing any one flat is at most (3/4)^k, and there are fewer than 2^(2m) flats. Thus k> 2m log(2)/log(4/3) suffices after collapsing duplicates.

At m=3 the missing set has at most one point. At m=4 it has at most six points, because distinct unordered pairs cannot have the same sum: the four endpoints would constitute a forbidden flat. The six-point Sidon set {0,e_1,e_2,e_3,e_4,(1,1,1,1)}, translated to avoid zero, attains the bound. At m=5 use the following finite check. Any bank spans the ambient space (a smaller span fails for a second hyperplane), so fix a basis inside the bank by an invertible change of coordinates. At each recursion any successful extension must choose at least one direction from the first still unhit flat. The budget-12 run closes all 2,396,745 nodes; the explicit budget-13 bank is 1,2,4,8,16,3,5,14,11,22,25,18,30. I also evaluate the actual probes over Z/4 separately against every hyperplane: 644 distinct signatures across the three orders and 7,696 raw answers.

```js
function replay(m,max){
const n=1<<m, parity=x=>{let z=0;while(x){z^=1;x&=x-1}return z;};
const want=new Set(); for(let a=1;a<n;a++)for(let b=1;b<n;b++)if(b!==a){
 let mask=0n;for(let x=1;x<n;x++)if(!parity(a&x)&&parity(b&x))mask|=1n<<BigInt(x);want.add(mask);}
const init=Array.from({length:m},(_,i)=>1<<i), base=init.reduce((a,x)=>a|(1n<<BigInt(x)),0n);
const flats=[...want].filter(x=>!(x&base));
let valid=null, nodes=0;
function dfs(bank,remaining,marks){
 nodes++;
 if(!remaining.length){valid=marks.slice();return true;}
 if(!bank)return false;
 let available=remaining.reduce((a,b)=>a|b,0n);
 let f=remaining[0];
 for(let x=1;x<n;x++){const bit=1n<<BigInt(x);if(!(bit&f&available))continue;
 if(dfs(bank-1,remaining.filter(z=>!(z&bit)),[...marks,x]))return true;}
 return false;
}
let logs=[];
for(let b=0;b<=max-m;b++){const start=nodes;const yes=dfs(b,flats,init);logs.push({b:b+m,checks:nodes-start,yes});if(yes)break;}
return {m,flats:want.size,unhit:flats.length,valid,nodes,logs};}

function verify(m,S){
 let seen=new Set();const n=2**m; let checks=0;
 for(let u=1;u<n;u++)for(let v=0;v<n;v++){
  if(v & (u&-u))continue;
  let out="";
  for(const x of S){
   let z=0;for(let j=0;j<m;j++)z+=((x>>j)&1)*(((u>>j)&1)+2*((v>>j)&1));
   out+=(z%2?0:z%4?1:2);checks++;
  }
  if(seen.has(out))throw Error("ambiguous");seen.add(out);
 }
 return {m, hyperplanes:seen.size, checks};
}
for(let m=3;m<=5;m++){const z=replay(m,15);console.log(z,verify(m,z.valid));}
```

This separates the cost of *finding* a chart from the cost of fixing simultaneous local covers. The construction is finite and does not supply transport across characteristic.
