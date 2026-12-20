# All seven depth-seven second-carry switches have sharp actual-prime spans

Take two windows of nine consecutive primes. Require equal span, equality at each of the nine mod-16 marks, and equality of the signed linear, zero-carry and first-carry contributions individually mod 16. Let the switch mask record which of the three valuation-two slots change parity. In the order (row,offset)=(0,3),(2,1),(2,3), these are bits 1,2,4.

[Cauchy](https://github.com/eliottcassidy2000/math/blob/99d0b7d1003bf4da699079a8946f2be20decc5d6/research/cauchy-gilbreath-each-second-carry-slot-prime-witness.md) isolated the three individual slots in a bounded sieve. [Lagrange](https://github.com/eliottcassidy2000/math/blob/6be6c621e3cf9727fe4e084edc8151fa90a3480b/research/lagrange-gilbreath-depth-seven-second-carry-global-span-50.md) closed the global lower bound for any apex flip and attained 50 in the middle slot. The diagram now closes for **every** nonzero mask. The minimum is over actual primes at any start, not a cutoff-dependent record.

| XOR mask (decimal) | Minimum span | Two starts | Sole relative offset changed | Actual half-gap apices |
|---:|---:|---|---|---|
| 1 | 58 | 1170327673, 890412793 | 34 → 18 | 9, 1 |
| 2 | 50 | 6080574551, 1335734087 | 8 → 24 | 9, 1 |
| 3 | 52 | 20223969547, 2712299371 | 34 → 18 | 4, 4 |
| 4 | 58 | 1542799873, 109088113 | 46 → 30 | 1, 9 |
| 5 | 54 | 599068849, 50221729 | 40 → 24 | 1, 1 |
| 6 | 46 | 1230331, 5293638907 | 18 → 34 | 5, 5 |
| 7 | 56 | 3133561547, 4663811387 | 30 → 14 | 8, 0 |

Each minimum is attained by changing just **one** aligned interior site by 16 in magnitude. The middle two-bit switches illustrate what the final mod-16 apex forgets: any even number of flipped slots cancels, and in these three particular witnesses the integer apices are already equal. With all three slots flipped, the span-56 witness changes 8 to 0. These are interior observations, not examples at the prime-2 wall.

## Why the bounds are global

Use Lagrange's finite obstruction: if both starts are above 7, any valid offset shape must omit a residue class mod 3,5,7. The census lists the 41,070 admissible-in-this-wheel shapes of half-span at most 29. It keeps the span, half-gap word mod 8 and each lower ledger separately; forgetting the first absolute residue mod 16 can only enlarge the candidate set. Recording the full three-bit mask of each surviving shape gives lower bounds 58,50,52,58,54,46,56 for masks 1,…,7. Add the actual windows starting at 3,5,7 directly; they do not change any minimum. A pair involving the even prime 2 must match that first mod-16 mark and therefore cannot have a distinct start.

For attainment, every interval in the table is trial-divided at every odd site, not just at the proposed primes. The same replay checks the ordered absolute mod-16 marks, each lower residue, each XOR mask and the one-site change. No prime conjecture is used.

## Standalone lower and upper certificates

```js
const R=[[1]];for(let n=1;n<=7;n++)R.push(Array.from({length:n+1},(_,j)=>(R[n-1][j-1]||0)+(R[n-1][j]||0)));
function ledger(X){
 let a=X.slice(1).map((x,i)=>(x-X[i])/2);
 const span=X[8]-X[0], gaps=a.map(x=>x%8).join(""), L=a.reduce((s,x,i)=>s+(-1)**(7-i)*R[7][i]*x,0);
 let S=[0,0,0],bit=0,h=0;
 for(let m=6;m>=0;m--)a=a.slice(1).map((x,i)=>{
  let z=R[m][i],j=0;while(!(z&1)){z/=2;j++}
  const d=Math.max(a[i]-x,0);S[j]+=(-1)**(m-i)*z*d;
  if(j===2)bit|=(d&1)<<h++;
  return Math.abs(a[i]-x);
 });
 if(a[0]!==L+2*S[0]+4*S[1]+8*S[2])throw Error("ledger");
 return {key:[span,gaps,L&15,S[0]&7,S[1]&3].join(":"),bit,apex:a[0]};
}
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true}
const T=new Map(), min=[1,2,3,4,5,6,7].map(()=>Infinity);let shapes=0;
function add(X){
 const {key,bit}=ledger(X),m=T.get(key)||0;const span=X[8]-X[0];
 for(let i=0;i<7;i++)if(m&(1<<(bit^[1,2,3,4,5,6,7][i])))min[i]=Math.min(min[i],span);
 T.set(key,m|1<<bit);
}
const P=[3,5,7],full=P.map(p=>(1<<p)-1);
function go(X,M){
 if(X.length===9){shapes++;add(X.map(x=>2*x));return}
 for(let x=X[X.length-1]+1;x<=29-(8-X.length);x++){
  const m=P.map((p,i)=>M[i]|1<<(x%p));if(m.some((w,i)=>w===full[i]))continue;go([...X,x],m);
 }
}
go([0],[1,1,1]);
const small=Array.from({length:100},(_,i)=>i).filter(x=>x%2&&prime(x));
for(let i=0;small[i]<=7;i++)add(small.slice(i,i+9));
if(shapes!==41070||min.join()!=="58,50,52,58,54,46,56")throw Error("minimum");
const W=[[[1170327673,[0,4,6,34,36,40,48,54,58]],[890412793,[0,4,6,18,36,40,48,54,58] ]],
 [[6080574551,[0,2,6,8,30,32,36,42,50]],[1335734087,[0,2,6,24,30,32,36,42,50] ]],
 [[20223969547,[0,6,12,34,36,40,42,46,52]],[2712299371,[0,6,12,18,36,40,42,46,52] ]],
 [[1542799873,[0,4,10,16,18,24,28,46,58]],[109088113,[0,4,10,16,18,24,28,30,58] ]],
 [[599068849,[0,4,10,18,22,40,42,52,54]],[50221729,[0,4,10,18,22,24,42,52,54] ]],
 [[1230331,[0,6,12,16,18,36,40,42,46]],[5293638907,[0,6,12,16,34,36,40,42,46] ]],
 [[3133561547,[0,2,6,30,32,36,42,44,56]],[4663811387,[0,2,6,14,32,36,42,44,56]]]];
W.forEach((pair,i)=>{
 if(pair[0][1].filter((x,j)=>x!==pair[1][1][j]).length!==1)throw Error("one-site");
 const laws=pair.map(([s,g])=>{
  const X=[];for(let x=s;x<=s+min[i];x+=2)if(prime(x))X.push(x);
  if(X.map(x=>x-s).join()!==g.join())throw Error("adjacency");
  return {...ledger(X),marks:X.map(x=>x%16).join(),X};
 });
 const [a,b]=laws;if(a.key!==b.key||a.marks!==b.marks||(a.bit^b.bit)!==[1,2,3,4,5,6,7][i]||((a.apex-b.apex)&15)!==([0,1,1,0,1,0,0,1][i+1]?8:0))throw Error("matching");
 console.log([min[i],a.apex,b.apex,a.bit,b.bit,a.key]);
});
```
