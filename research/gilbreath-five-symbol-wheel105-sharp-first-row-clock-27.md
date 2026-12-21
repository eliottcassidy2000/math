# A sharp 27-gap, five-bit clock for equal first-difference rows on wheel105

Euler's [25-gap three-bit clock](https://github.com/eliottcassidy2000/math/blob/047af82aa8106e28f3f132070e231d4158cf431d/research/euler-gilbreath-five-symbol-wheel105-25-gap-clock.md) admits a denser successor. Its asymptotic rate is in fact optimal **within the same-first-row model**.

**Theorem.** For half-gaps in {1,...,5} on wheel105, with a fixed initial residue and first gap, the largest fiber with the entire first absolute-difference row and total span fixed has exponential growth base exactly

> 32^(1/27) = 2^(5/27).

A 27-gap closed block spends span105, returns to residue1 and last gap1, and has 32 alternatives with literally the same first difference row. No same-first-row repeating clock has larger exponential rate. The larger class defined only by all leading apices, without fixing the entire first difference row, is not bounded by this theorem.

## Five independent local repairs

Starting at residue1 with a previous gap1, use
```
5454 P 4 Q 4 P 4 Q 4 P 45451
P ∈ {35,53},   Q ∈ {3245,5423}.
```
There are three independently chosen short repairs P and two longer repairs Q, giving 2^5 variants. Each P has span8 and the same difference row between its adjacent 4s. Each Q has span14 and identical internal difference row (1,2,1), with matching first and last differences to its bounding 4s. Every one of the 32 variants passes 3,5,7; all have length27 and total span105 (the physical endpoint increments by210). The next block begins with5 after the last gap1, so the seams are also identical. Concatenation yields 32^q paths at lengths27q, with the same full leading-apex register as a consequence.

The jump from 8 to 32 is not five independently added short switches: the two long exchanges preserve the ordered internal 1,2,1 stencil. The clock thus joins 3 and5 through an additional even-axis 2/4 channel, precisely where the 25-gap block was leaving freedom unused.

## Exact universal upper in the first-row model

A state is (r,g), r a unit mod105, g the current half-gap from1..5, with r−2g also a unit. There are 95 such states. A labelled transition of label d chooses g' in {g−d,g+d}∩{1,...,5} with r+2g' a unit, and moves to (r+2g',g'). For a fixed first-difference word, the count vector of all legal paths evolves by one of five nonnegative integer matrices. A vector dominated componentwise by another can be omitted: every continuation is also dominated. Initialize with all singleton states, take all possible next labels, and retain only the maximal vectors at each step.

The resulting exact antichains satisfy

> A_75 = 32 A_48.

This finite scaled equality proves A_(n+27)=32 A_n for every n≥48 by positive homogeneous transfer. In particular the maximum total path count, and separately the maximum count into any one ending state, scale by 32 for every 27 further labels. Pinning the span and endpoint only deletes paths, so the antichain bound gives an asymptotic upper of 32^(1/27) even without pinning. The explicit repeating 32-choice block attains it on the pinned span model. Allowing an arbitrary leftover suffix of bounded length does not affect the exponential rate: extend the fixed common endpoint along one legal deterministic fragment of the same block, keeping every old alternative and the same label row.

## Exact replay

```js
const W=105, ok=x=>x%3&&x%5&&x%7,V=Array.from({length:W},(_,i)=>i).filter(ok),S=[];
for(let r of V)for(let g=1;g<=5;g++)if(ok((r-2*g+W)%W))S.push([r,g]);
const id=new Map(S.map((x,i)=>[x.join(),i])),N=S.length;
if(N!==95)throw Error("state count");
const T=S.map(([r,g])=>Array.from({length:5},(_,d)=>[g-d,g+d].filter((x,i,a)=>x>=1&&x<=5&&a.indexOf(x)===i&&ok((r+2*x)%W)).map(h=>id.get([(r+2*h)%W,h].join()))));
let A=S.map((_,i)=>{let v=Array(N).fill(0);v[i]=1;return v}),old;
for(let n=1;n<=75;n++){
 const M=new Map();
 for(let x of A)for(let d=0;d<5;d++){let v=Array(N).fill(0);for(let i=0;i<N;i++)if(x[i])for(let j of T[i][d])v[j]+=x[i];if(v.some(x=>x))M.set(v.join(),v)}
 const C=[...M.values()].sort((a,b)=>b.reduce((s,x)=>s+x,0)-a.reduce((s,x)=>s+x,0)),B=[];
 for(let x of C)if(!B.some(y=>y.every((z,i)=>z>=x[i])))B.push(x);
 A=B;if(n===48)old=A;if(n===75){
  const x=A.map(v=>v.join()).sort().join(";"),y=old.map(v=>v.map(a=>32*a).join()).sort().join(";");
  if(x!==y)throw Error("period");
 }
}
let rows=new Set(),words=new Set();
for(let mask=0;mask<32;mask++){
 const P=i=>(mask>>i&1)?"53":"35",Q=i=>(mask>>i&1)?"5423":"3245";
 const w="5454"+P(0)+"4"+Q(1)+"4"+P(2)+"4"+Q(3)+"4"+P(4)+"45451";
 let x=1,D=[],last=1;for(let g of [...w].map(Number)){x+=2*g;if(!ok(x))throw Error("wheel");D.push(Math.abs(g-last));last=g}
 if(w.length!==27||x!==211||last!==1)throw Error("closed span");
 words.add(w);rows.add(D.join());
}
if(words.size!==32||rows.size!==1)throw Error("different row");
console.log({states:N,base:32**(1/27),fibers:words.size});
```

This is an exact growth theorem for a quotient stronger than the leading-apex quotient. The upper keeps the full first difference word and the same physical state, rather than silently replacing the marked row by independent parity symbols. No claim of prime adjacency is made.
