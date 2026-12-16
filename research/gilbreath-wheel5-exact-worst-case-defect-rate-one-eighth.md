# Wheel 5 has exact worst-case repair rate one eighth

Further to the [one-in-nine all-prime lower bound](https://github.com/eliottcassidy2000/math/blob/a3f517979e8b8cf884c4a7b1a0b62a2f5f4c9e81/research/gilbreath-first-two-defect-words-and-one-ninth-lower-bound.md): for eligible n-letter words, the largest minimum number of defects required by **prime 5 alone** is exactly
```
max(0, floor((n−4)/8)).
```
It is the same for either nonzero common absolute half-gap difference residue c=1,2. Consequently the worst-case **all-prime** rate is at least 1/8, while the [current universal all-prime upper bound](https://github.com/eliottcassidy2000/math/blob/04227e841b0fc0919ec8662c0f4c7ba1c9a0bcc6/research/gilbreath-universal-repair-one-fifth-block-bound.md#the-eligible-word-condition-improves-the-ratio-to-421) is 4/21. This does not prove that prime 5 attains the all-prime maximum.

## The finite weighted observer

At 5 retain a pair (x,g) consisting of the current nonzero point x and preceding half-gap g mod 5. The previous point x−2g must be nonzero; there are 16 states. Appending a letter fixes the sign s of the ordinary increment in the c=1 model. The transition to (x+2h,h) has cost 0 if h=g+s mod 5, cost 1 otherwise, and is disallowed if x+2h vanishes. The first two letters allow all 16 states at cost zero by independent CRT with mod 3. For c=2 the sign reverses and magnitude doubles relative to c=1, so multiplying all mod-5 states by −2 identifies the two repair problems.

This model gives the exact minimum for prime 5 rather than just a relaxation. A tape gives a path whose weight is no larger than its defect count. Conversely lift a path by dividing it at cost-one edges, lifting each first gap modulo 15, then imposing the exact signed unit steps inside each run. At each split choose a suitable multiple of 15 to preserve the required sign and have difference greater than c. A common large translation of all gaps gives positivity without altering any modular mark. Thus the path's cost can be realized exactly.

Take the vector of minimal costs to the 16 states for each word, and subtract its smallest coordinate. The normalized entries are all in {0,1,2}: from any best state, two unrestricted resets can reach any admissible final state (its previous point is nonzero by definition); the minimum cannot decrease. The first two steps also obey this bound. The last two letters and that vector determine both the next normalized state and the increment of the minimum. The reachable deterministic weighted graph has 4,420 vertices. Maximizing accumulated increments over words is now a finite max-plus recurrence, not a sampled fit.

## Exact recurrence certificate

In the replay below step k appends k letters to the two-letter start. Write D_k for the vector of maximum accumulated increments by destination state; starts are at zero and unreachable states at −∞. After checking steps 0,...,85, the *entire vector* obeys D_85=D_53+4 on reachable coordinates, with identical unreachable coordinates. The same autonomous recurrence proves D_(k+32)=D_k+4 forever for k≥53. During the checked window the maxima equal max(0,floor((k−2)/8)), which therefore holds for all k. Since n=k+2, this gives the claimed formula. One explicit long family uses prefix `12211212` followed by repetitions of `12121212211221212121212112211212`; after entry the normalized state returns every 32 letters, adding four defects.

```javascript
const S=[], I=new Map();
for(let x=1;x<5;x++)for(let g=0;g<5;g++)if((x+10-2*g)%5){
 I.set(x+":"+g,S.length);S.push([x,g]);
}
const T=[-1,1].map(s=>S.map(([x,g])=>S.filter(([y,h])=>(x+2*h)%5===y)
  .map(([y,h])=>[I.get(y+":"+h),(g+s+5)%5===h?0:1])));
const V=[], E=[], names=new Map(), starts=[];
function add(a,b,d){
 const key=a+""+b+":"+d.join("");
 if(names.has(key))return names.get(key);
 const i=V.length;names.set(key,i);V.push([a,b,d]);E.push([]);return i;
}
for(let a=1;a<=2;a++)for(let b=1;b<=2;b++)starts.push(add(a,b,Array(16).fill(0)));
for(let i=0;i<V.length;i++){
 const [a,b,d]=V[i];
 for(let c=1;c<=2;c++)if(!(a===b&&b===c)){
  const t=T[(a+b+c)%3===2?1:0], v=Array(16).fill(Infinity);
  for(let j=0;j<16;j++)for(const [l,w] of t[j])v[l]=Math.min(v[l],d[j]+w);
  const z=Math.min(...v), u=v.map(x=>x-z);
  if(u.some(x=>x<0||x>2))throw Error("range");
  E[i].push([add(b,c,u),z,c]);
 }
}
if(V.length!==4420)throw Error("size");
let D=Array(V.length).fill(-Infinity), saved;
for(let j of starts)D[j]=0;
for(let k=0;k<=85;k++){
 if(Math.max(...D)!==Math.max(0,Math.floor((k-2)/8)))throw Error(k);
 if(k===53)saved=D;
 if(k===85 && !D.every((x,i)=>x===saved[i]+4))throw Error("period");
 const B=Array(V.length).fill(-Infinity);
 E.forEach((row,i)=>row.forEach(([j,w])=>{B[j]=Math.max(B[j],D[i]+w);}));
 D=B;
}
let prefix="12211212", block="12121212211221212121212112211212";
let z=names.get(prefix.slice(0,2)+":"+Array(16).fill(0).join(""));
for(const c of prefix.slice(2)){z=E[z].find(e=>e[2]===+c)[0];}
let at=z, cost=0;
for(const c of block){const [j,w]=E[z].find(e=>e[2]===+c);z=j;cost+=w;}
if(at!==z||cost!==4)throw Error("explicit cycle");
```

The construction uses the [shared-wheel repair budget](https://github.com/eliottcassidy2000/math/blob/4705bc47b4b98f428cff0f3b64aa6ebf5c7ad8ad/research/gilbreath-wheel-universal-sparse-defect-repair.md) for what a defect may accomplish, the [marked Sudoku seam](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md) for what boundary information must stay named, and the [named-anchor Witt example](https://github.com/eliottcassidy2000/math/blob/e8c87ffa29c32881fdfd15be4593e196c1b152f6/research/ramanujan-witt-one-rail-odd-precision-closed-erasure.md) for the distinction between an optimized final endpoint and demanding a particular one. This is not a claim about actual consecutive primes.
