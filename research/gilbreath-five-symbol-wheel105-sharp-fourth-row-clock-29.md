# Fourth-row wheel105 clock: completing both ternary registers

At the [third row](https://github.com/eliottcassidy2000/math/blob/e83c509aa6b64725bf7a5f6d364855660dfb2177/research/gilbreath-five-symbol-wheel105-sharp-third-row-clock-29.md) the sharp 29-gap clock had 72 alternatives, with two three-way permutations of {3,3,5}. Forgetting just one more row restores exactly one new alternative, 515, to each of those registers.

**Theorem.** With five-symbol gaps on wheel105, fixed initial residue and first four gaps, the full fourth absolute-difference row and pinned total span have sharp exponential growth base **128^(1/29)**. One 29-gap block is

```
5424 A 343 B 4 C 4 D 343 E 42451
A,E ∈ {335,353,515,533}
B,C,D ∈ {35,53}.
```

All 4·2·2·2·4=128 choices independently pass the wheel, spend the same half-gap span105, and return to residue1 with the same final four gaps2,4,5,1. The first four gaps5,4,2,4 and common fourth difference row fix all leading-apex reports. The boundary joins have the same fourth row as well. Thus the exponent is attained by repeatable pinned-span blocks.

This is a literal ternary-to-fully-binary upgrade: the third-row register knows whether the two letters 3 are a permutation, while the fourth-row register retains their combined span but also permits the reflected 5,1,5 packet. The same seven independent bits now live in five physical register positions. The middle exchanges are unchanged.

## Exact all-length upper

Use the local state (current residue, last gap, last first difference, last second difference, last third difference), initialized over all four-gap realizable wheel states. There are 481 states. A labelled transition chooses a legal new gap, computes the four successive absolute differences and emits the last as its label; the first four coordinates give the next state. Keep the componentwise maximal count vectors under the five nonnegative matrices. The exact antichains satisfy
```
A_87 = 128 A_58.
```
By positive homogeneous transfer this gives the 29-step multiplier 128 at every later height. Their maximal total path count upper-bounds all pinned fibers, and the block above attains the asymptotic base. As before, this is an all-length theorem **only for the stated row quotient**, not yet the entire leading-apex-only quotient.

## Replay

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(105,4),N=S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i));
if(N!==481)throw Error("states");
function sparse(v){let nz=[],mask=0n,sum=0,key="";for(let i=0;i<N;i++)if(v[i]){nz.push(i);mask|=B[i];sum+=v[i];key+=i+":"+v[i]+",";}return {v,nz,mask,sum,key}}
let A=S.map((_,i)=>sparse(S.map((_,j)=>j===i?1:0))),old;
for(let n=1;n<=87;n++){
 let M=new Map();for(let x of A)for(let d=0;d<5;d++){let v=new Float64Array(N);for(let i of x.nz)for(let j of T[i][d])v[j]+=x.v[i];let z=sparse(v);if(z.nz.length)M.set(z.key,z)}
 let C=[...M.values()].sort((a,b)=>b.sum-a.sum),A2=[];for(let x of C)if(!A2.some(y=>(x.mask&~y.mask)===0n&&x.nz.every(i=>y.v[i]>=x.v[i])))A2.push(x);A=A2;
 if(n===58)old=A;
 if(n===87){let K=new Set(A.map(x=>x.key));if(A.length!==old.length||!old.every(x=>K.has(x.nz.map(i=>i+":"+128*x.v[i]+",").join(""))))throw Error("period")}
}
let words=new Set(),R=new Set();
for(let a of ["335","353","515","533"])
for(let b of ["35","53"])
for(let c of ["35","53"])
for(let d of ["35","53"])
for(let e of ["335","353","515","533"]){
 let w="5424"+a+"343"+b+"4"+c+"4"+d+"343"+e+"42451",p=1,E=[1,4,3,2],row=[];
 for(let g of [...w].map(Number)){p+=2*g;if(!(p%3&&p%5&&p%7))throw Error("wheel");let x=g,A=[x];for(let y of E)A.push(x=Math.abs(x-y));row.push(A.pop());E=A;}
 if(w.length!==29||p!==211||E.join()!=="1,4,3,2")throw Error("span seam");words.add(w);R.add(row.join(""));
}
if(words.size!==128||R.size!==1||[...R][0]!=="10110111100000011000000111101")throw Error("row");
```

The concrete sequence of sharp row-memory growth constants under this wheel is now
```
row 1: 32^(1/27)
row 2: 72^(1/33)
row 3: 72^(1/29)
row 4: 128^(1/29).
```
All are attained with exact span105 and a closed marked boundary. The quotient hierarchy exposes how more raw words become indistinguishable while the common geometric join and integral span are retained. No prime-realizability inference is made.
