# Sharp 33-gap second-difference clock on wheel105: 72-way splice

The [first-difference-row rate 32^(1/27)](https://github.com/eliottcassidy2000/math/blob/b910f9f2e7ba84f17f029bcac865665f9d2da6dc/research/gilbreath-five-symbol-wheel105-sharp-first-row-clock-27.md) changes when one coarsens the observation by exactly one more difference row.

**Theorem.** In the five-symbol wheel105 model, with initial residue and first two gaps fixed, with the whole *second* absolute-difference row and total span pinned, the sharp exponential growth base is

> 72^(1/33) ≈ 1.1383683,

strictly larger than 32^(1/27)≈1.1369629. A 33-gap block spends span105, returns to residue1 with the same last two gaps, and has 72 alternatives. No closed clock in this second-row model can have a higher exponential rate. The unrestricted leading-apex quotient remains separate.

## The 3×2×2×2×3 packet

Use the following grammar:
```
512 A 4 B 4 C 4 D 4 E 2151

A ∈ {123435,123453,343233}
B ∈ {3245,5423}
C ∈ {35,53}
D ∈ {3245,5423}
E ∈ {332343,354321,534321}.
```
There are 3·2·2·2·3=72 independently chosen packets. Each has length33, span105, begins 5,1 and ends 5,1. Starting at residue1, every marked point is a unit mod105. The second difference row is identical for all 72 words and across joins. Their *first* difference rows need not coincide: the new ternary choices A,E use the extra freedom that appears when the first difference itself becomes an unobserved intermediary. Fixing the initial two gaps and the second difference row fixes all leading exits. Repeating q blocks yields 72^q words at length33q. This is a fully pinned-span fiber; the loop is not created by pooling different totals.

## Exact finite transfer and sharp upper

The local state is (r,g,d): residue r, last raw gap g, previous absolute difference d. Keep a state iff it is realizable by two wheel-legal gaps ending at r. There are 166 states. A second-row label e allows precisely those next gaps h such that r+2h is a unit and
```
abs(abs(h−g)−d) = e.
```
It moves to (r+2h,h,abs(h−g)). This is the correct one-more-row Markov register, retaining the value that the first-row observation had previously fixed. Propagate all maximal multiplicity vectors under the five labelled transitions, discarding dominated vectors because each transition is nonnegative.

The exact antichains at depths 175 and 208 satisfy
```
A_208 = 72 A_175.
```
Consequently all subsequent 33-step intervals multiply the antichain by 72. The maximum total path count (before pinning span) has sharp exponential upper 72^(1/33). The explicit block attains it with a single fixed span and common end state; bounded leftover fragments keep the same asymptotic base at arbitrary lengths.

The frame (1,1,4) corresponds to having just read the last two gaps5,1 at residue1. One common 33-label word is
```
003000001100110011001100110000030
```
from that state, with exactly 72 returning paths. Since 33 positive gaps at most5 spending multiples of105 can only spend105, the pinned span is automatic at this closed return.

## Exact replay of upper and lower

```js
const W=105,ok=x=>x%3&&x%5&&x%7,V=Array.from({length:W},(_,i)=>i).filter(ok),S=[],seen=new Set();
for(let r of V)for(let g=1;g<=5;g++){let p=(r-2*g+W)%W;if(!ok(p))continue;for(let h=1;h<=5;h++)if(ok((p-2*h+W)%W)){let k=[r,g,Math.abs(g-h)];if(!seen.has(k.join())){seen.add(k.join());S.push(k)}}}
const id=new Map(S.map((x,i)=>[x.join(),i])),N=S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i));
if(N!==166)throw Error("state count");
const T=S.map(([r,g,d])=>Array.from({length:5},(_,e)=>Array.from({length:5},(_,i)=>i+1).filter(h=>Math.abs(Math.abs(h-g)-d)===e&&ok((r+2*h)%W)).map(h=>id.get([(r+2*h)%W,h,Math.abs(h-g)].join()))));
function sparse(v){let nz=[],mask=0n,sum=0,key="";for(let i=0;i<N;i++)if(v[i]){nz.push(i);mask|=B[i];sum+=v[i];key+=i+":"+v[i]+",";}return {v,nz,mask,sum,key}}
let A=S.map((_,i)=>sparse(S.map((_,j)=>j===i?1:0))),old;
for(let n=1;n<=208;n++){
 let M=new Map();for(let x of A)for(let e=0;e<5;e++){let v=new Float64Array(N);for(let i of x.nz)for(let j of T[i][e])v[j]+=x.v[i];let z=sparse(v);if(z.nz.length)M.set(z.key,z)}
 let C=[...M.values()].sort((a,b)=>b.sum-a.sum),D=[];for(let x of C)if(!D.some(y=>(x.mask&~y.mask)===0n&&x.nz.every(i=>y.v[i]>=x.v[i])))D.push(x);A=D;
 if(n===175)old=A;if(n===208){let K=new Set(A.map(x=>x.key));if(A.length!==old.length||!old.every(x=>K.has(x.nz.map(i=>i+":"+72*x.v[i]+",").join(""))))throw Error("scaled period");}
}
const R=new Set(),words=new Set();
for(let a of ["123435","123453","343233"])
for(let b of ["3245","5423"])
for(let c of ["35","53"])
for(let d of ["3245","5423"])
for(let e of ["332343","354321","534321"]){
 let w="512"+a+"4"+b+"4"+c+"4"+d+"4"+e+"2151",p=1,g=1,last=4,row=[];
 for(let x of [...w].map(Number)){p+=2*x;if(!ok(p))throw Error("wheel");let z=Math.abs(x-g);row.push(Math.abs(z-last));last=z;g=x;}
 if(w.length!==33||p!==211||g!==1||last!==4)throw Error("seam");
 R.add(row.join(""));words.add(w);
}
if(R.size!==1||words.size!==72||[...R][0]!=="003000001100110011001100110000030")throw Error("block");
```

As in the first-row transfer, the finite equality is an exact homogeneous induction, not an extrapolation. All integer counts through depth 208 are exactly representable in the replay's numeric type. This construction gives a controlled example of higher-order tensor compression increasing the size of a common fiber while retaining the same marked span and join; it is not a consecutive-prime construction.
