# Exact rare-tail ranking for the twelve-endpoint shift-30 wheel

Protect all twelve half-offsets (0,30,62,99,137,167,215,245,275,305,335,365). An odd start (S) selects a forbidden half-offset class (-S/2mod p) at each odd prime; endpoint protection forbids choosing any class occupied by a marked address. See the [named joint-residue census](https://github.com/eliottcassidy2000/abstract-structures/blob/17afea4e749118157216e82a3f6407ad4314f30e/abstract-concepts/gilbreath-shift-thirty-joint-residue-weights.md). Rather than use a first-moment proxy, compute the exact distribution of remaining odd interior sites when a wheel through 13 is extended to 29. This is a finite CRT model, not a prediction of the actual primes and not a prime packet.

There are 32 endpoint-compatible rows modulo 30030. Each has (7\cdot9\cdot14\cdot18=15876) compatible extensions from primes 17,19,23,29. Over all 508032 extensions the sharp minimum number of live interiors is **95**, attained by exactly four extensions. Crucially, the row that minimizes the conditional mean and has the fewest possible live sites at the opening does **not** attain 95.

| Objective for the extension through 29 | Unique best row mod 30030 | Sites before extension | Attaining extensions out of 15876 |
|---|---:|---:|---:|
| Leave at most 95 | 20959 | 128 | 2 |
| Leave at most 96 | 6763 | 127 | 12 |
| Leave at most 97 | 4453 | 127 | 61 |

The remaining two extensions at 95 come from starts 4579 and 15919 modulo 30030, respectively. Row 4453 is the unique minimum-mean choice, with total survivor count 1620634 over all its extensions. It has no 95-site extension, and just 5 at 96. Row 20959 starts with one more unresolved site and ranks eighth by conditional mean, yet is twice as likely as any other row to reach the rarest attainable target. Ranking by expected survivors and ranking by the finite lower tail are different even at the same search depth.

The enumeration keeps a bit per actual address. The legal residue mask at each prime deletes exactly the current addresses in its named class. Every combination corresponds to exactly one compatible CRT extension, so no independence assumption on the sites is used. The [eleven-endpoint first-moment reversals](https://github.com/eliottcassidy2000/math/blob/0098951feaef834614ad76cc1493d296eb8957e1/research/gilbreath-shift-thirty-wheel-survivor-hazard-reversals.md) concern a different endpoint set and a different objective. For this twelve-endpoint finite model, which score to use depends on how aggressive the downstream search can afford to be.

```js

const E=[0,30,62,99,137,167,215,245,275,305,335,365];
const X=Array.from({length:364},(_,i)=>i+1).filter(x=>!E.includes(x));
const P=[3,5,7,11,13,17,19,23,29,31];
const H=p=>Array.from({length:p},(_,r)=>r).filter(r=>!E.some(x=>x%p===r));
const M=p=>H(p).map(r=>[r,X.reduce((s,x,i)=>x%p===r?s|(1n<<BigInt(i)):s,0n)]);
const B=P.map(M);const pc=n=>{let c=0;for(;n;n&=n-1n)c++;return c;};
const A=(1n<<BigInt(X.length))-1n,row=[];
for(const a of B[1])for(const b of B[3])for(const c of B[4]){
 const U=A&~(B[0][0][1]|a[1]|B[2][0][1]|b[1]|c[1]);
 let h=Array(355).fill(0),h23=Array(355).fill(0);
 for(const q of B[5])for(const r of B[6])for(const s of B[7]){
  const V=U&~(q[1]|r[1]|s[1]);h23[pc(V)]++;
  for(const t of B[8])h[pc(V&~t[1])]++;
 }
 let n=pc(U),avg=h.reduce((u,x,i)=>u+x*i,0),avg23=h23.reduce((u,x,i)=>u+x*i,0),trim=h.map((x,i)=>[i,x]).filter(z=>z[1]);
 row.push({a:[a[0],b[0],c[0]],n,avg,avg23,trim,h23:h23.map((x,i)=>[i,x]).filter(z=>z[1]),minimum:trim[0][0],atMin:trim[0][1]});
}

const tail=(r,k)=>r.trim.filter(([n])=>n<=k).reduce((a,[n,c])=>a+c,0);
const R=row.map(r=>{
 const x=Array.from({length:15015},(_,i)=>2*i+1).filter(s=>[3,5,7,11,13].every((p,i)=>(s+2*[1,r.a[0],3,r.a[1],r.a[2]][i])%p===0));
 if(x.length!==1)throw Error("CRT");return {...r,s:x[0]};
});
if(R.length!==32||R.some(r=>r.trim.reduce((a,[n,c])=>a+c,0)!==15876))throw Error("rows");
const best=k=>{const top=Math.max(...R.map(r=>tail(r,k)));return [top,R.filter(r=>tail(r,k)===top).map(r=>r.s)];};
for(const [k,v,s] of [[95,2,20959],[96,12,6763],[97,61,4453]])if(JSON.stringify(best(k))!==JSON.stringify([v,[s]]))throw Error("tail");
if(Math.min(...R.map(r=>r.minimum))!==95||R.reduce((a,r)=>a+tail(r,95),0)!==4||
 R.reduce((a,b)=>a.avg<b.avg?a:b).s!==4453)throw Error("optimum");
```

## Validation on the deeper cap-73 census

I replayed the [exact branch-and-bound cap-73 list](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) and projected all 78 optimal twelve-endpoint classes back to their physical starts modulo 30030. They come from **4453 (6), 21673 (28), and 20959 (44)**. For the middle row it is the residue tuple (1,1,3,4,12) in prime order (3,5,7,11,13).

Exactly 44 of the 78 also reach 95 at cap 29. They all pass through the *same* cap-29 prefix, namely the excluded half-offset residues (1,3,3,9,5,9,13,2,6) in prime order (3,5,7,11,13,17,19,23,29). Of the 4 global optima at cap 29, only that prefix reaches a cap-73 optimum. So keeping just the lowest-mean cap-13 row would retain 6 optimal deeper rows, whereas selecting by the extreme lower-tail probability keeps 44. Keeping all four minimum-count cap-13 rows still misses every cap-73 optimum from 20959. These are wheel-class counts, not prime-tuple frequencies.

After defining `compute` and `P` from the linked cap-73 replay:
```js
let last;
for(let j=1;j<=P.length;j++)last=compute(12,P.slice(0,j),last?.example??[]);
const prefixes=new Map(), target="1,3,3,9,5,9,13,2,6";
let shared=0;
for(const row of last.opts){
 const k=row.slice(0,5).join();
 prefixes.set(k,(prefixes.get(k)??0)+1);
 if(row.slice(0,9).join()===target)shared++;
}
if(last.best!==51||last.opts.length!==78||shared!==44||
 prefixes.get("1,1,3,1,3")!==6||prefixes.get("1,1,3,4,12")!==28||
 prefixes.get("1,3,3,9,5")!==44)throw Error("cap-73 projections");
```
