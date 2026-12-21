# A third-row 29-gap clock: the ternary repairs become permutations

The [wheel105 second-row rate](https://github.com/eliottcassidy2000/math/blob/ea5a6fd5ef844a7052fbefcdb93fcf5f7ed74eb1/research/gilbreath-five-symbol-wheel105-sharp-second-row-clock-33.md) is 72^(1/33). Coarsening by one more difference row preserves 72 alternatives while reducing the block length from 33 to 29.

**Theorem.** For five-symbol wheel105 words with the first three gaps and their entire third absolute-difference row fixed, and exact span pinned, the sharp asymptotic fiber growth base is **72^(1/29)≈1.15889996**. This is attained by a 29-gap closed block.

```
5424 A 343 B 4 C 4 D 343 E 42451
A,E ∈ {335,353,533}
B,C,D ∈ {35,53}.
```
The 3×2×2×2×3=72 independent choices spend span105, have the same initial three gaps5,4,2 and final three gaps4,5,1, and exactly the same third difference row. From residue1 they return to residue1. They also have identical full leading-apex lists because the first three raw gaps and the third row are fixed. All joins preserve the third-difference register.

The third-row readout transforms the formerly nontrivial ternary repairs into literal permutations of the multiset {3,3,5}, while the three middle exchanges are the familiar {3,5} switches. This is a direct gluing geometry of forgotten rows and retained local jets rather than a count coincidence.

## Sharp upper in the fixed-row model

Use a state consisting of current wheel residue and the last three entries of the right-edge difference register, with values realized by any three legal raw gaps. For each next gap h, update the triangular right edge by the common absolute-difference sweep; the newly computed fourth entry is the observed third difference, and the first three entries form the next state. There are 282 states.

For each possible labelled row prefix, its multiplicity vector evolves by one of five positive integer matrices. Keep only the componentwise maximal count vectors because all future transfers are monotone. The exact antichains obey A_97=72 A_68, a scaled equality after 29 steps. It proves the same period at every subsequent length, giving 72^(1/29) as the sharp asymptotic upper even before pinning the actual span. The explicit closed block attains it in the pinned model.

## Exact replay

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(105,3),N=S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i));
if(N!==282)throw Error("states");
function sparse(v){let nz=[],mask=0n,sum=0,key="";for(let i=0;i<N;i++)if(v[i]){nz.push(i);mask|=B[i];sum+=v[i];key+=i+":"+v[i]+",";}return {v,nz,mask,sum,key}}
let A=S.map((_,i)=>sparse(S.map((_,j)=>j===i?1:0))),old;
for(let n=1;n<=97;n++){
 let M=new Map();for(let x of A)for(let d=0;d<5;d++){let v=new Float64Array(N);for(let i of x.nz)for(let j of T[i][d])v[j]+=x.v[i];let z=sparse(v);if(z.nz.length)M.set(z.key,z)}
 let C=[...M.values()].sort((a,b)=>b.sum-a.sum),A2=[];for(let x of C)if(!A2.some(y=>(x.mask&~y.mask)===0n&&x.nz.every(i=>y.v[i]>=x.v[i])))A2.push(x);A=A2;
 if(n===68)old=A;
 if(n===97){let K=new Set(A.map(x=>x.key));if(A.length!==old.length||!old.every(x=>K.has(x.nz.map(i=>i+":"+72*x.v[i]+",").join(""))))throw Error("period")}
}
let words=new Set(),R=new Set();
for(let a of ["335","353","533"])
for(let b of ["35","53"])
for(let c of ["35","53"])
for(let d of ["35","53"])
for(let e of ["335","353","533"]){
 let w="5424"+a+"343"+b+"4"+c+"4"+d+"343"+e+"42451",p=1,E=[1,4,3],row=[];
 for(let g of [...w].map(Number)){p+=2*g;if(!(p%3&&p%5&&p%7))throw Error("wheel");let x=g,A=[x];for(let y of E)A.push(x=Math.abs(x-y));row.push(A.pop());E=A;}
 if(w.length!==29||p!==211||E.join()!=="1,4,3")throw Error("span seam");words.add(w);R.add(row.join(""));
}
if(words.size!==72||R.size!==1||[...R][0]!=="33211012111111101111111210112")throw Error("row");
```

This is an all-length sharp asymptotic theorem for the third-row quotient. The exact span and first three raw gaps ensure the lower bound is genuinely a leading-apex ambiguity as well. There is no claim that synthetic wheel-admissible packets are realized by consecutive primes, nor that the third-row bound already controls the broader exit-only fiber.
