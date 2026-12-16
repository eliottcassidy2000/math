# Shared calibration for the consecutive-coefficient Petersen bank

The [311/312-wrap exact edge bank](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) can use **one shared calibration stage instead of a second product for every edge**. For the listed coefficient assignment on either rail, four noiseless adaptive threshold replies calibrate all fifteen edges. Seven replies are necessary and sufficient with one wrong threshold report, ten with two. Those are counts for the threshold stage alone. With a fixed, XOR-linear calibration bank the exact cost is nine noiseless extra bits, not four.

Let the hidden scale have coefficient a. Normalize every parity by XOR with the known product parity. For an edge of coefficients b<c the product is bcM, using the notation of the linked construction. Outside the endpoints,
 
    floor(bc/a) = b+c−a − 1_{b<a<c},

because bc/a=b+c−a+(b−a)(c−a)/a and the nonzero remainder has magnitude less than one. For sufficiently large M both rival orders have this floor. At the endpoints the lower order takes b+c−a, and the upper takes one less. Thus after one known edge-dependent flip by parity(b+c), the intact baseline at hidden coefficient a is
 
* parity(a) XOR 1_{b≤a≤c} on plus, where intact is the upper order,
* parity(a) XOR 1_{b<a<c} on minus, where intact is the lower order.

Consequently one scale readout calibrates the whole incidence word (including when the actual history is broken). Among the ten possible scales all baseline signatures are distinct, and the span of the fifteen baseline rows together with the constant row has rank ten over F₂ on both rails. Both checks are in the replay. Therefore no procedure recovering the full template can distinguish fewer than ten possible outcomes; and if fixed calibration bits must be used by XOR, at least nine bits are needed modulo constants.

## Physical threshold queries

Between the larger order at one coefficient and the smaller order at the next coefficient, both histories at earlier scales have quotient one and both histories at later scales have quotient zero. In fact the entire interval is below twice the minimum order, and has width Θ(M). Each threshold therefore has arbitrarily many distinct diagonal-cell realizations for sufficiently large M, all inside the shared square, even for repeated thresholds. Nine such prefix bits with the constant span all functions on ten scales, giving the matching fixed XOR-linear upper bound. Four comparisons by ordinary binary search suffice if feedback is noiseless (three bits cannot distinguish ten signatures).

For one or two faulty threshold reports, keep a set of scales for each possible number of errors already spent. At every node choose one of the nine thresholds and require that both outcomes can be finished. The code checks the exact optimum with repeated thresholds allowed. The state weight bound sums over still-possible scales the number of remaining error-position patterns; for any one scale these patterns yield distinct transcripts even under adaptive queries. For example, six reads with one error would need 10·7>64 different transcripts. The two-error nine-read failure requires the recurrence.

With the calibrated scale known after seven reads, the fifteen one-cell edge replies, if all wanted, can be normalized without a second per-edge reference. This is **22 physical cells** rather than the paired 30, and with up to one wrong cell overall the calibrated edge word has at most one wrong coordinate. With two wrong cells, ten threshold reads and fifteen edge reads use 25 physical queries and leave at most two wrong edge coordinates. A Petersen star has weight three, so the latter statement does **not** imply that its incidence word alone detects a break under two errors. If detecting the history is the only goal, after scale recovery one can instead read three or five fresh products inside its first strip and use majority. These claims fix the cited coefficient bank and distinguish calibration cost, branch identification, and edge-word recovery.

```js
const edges=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
const C=[297,298,303,299,304,305,306,300,301,302];
for(const rail of [0,1]){
 const a=C.map(x=>x+rail);
 const R=edges.map(([i,j])=>a.reduce((m,x,l)=>{
   const b=Math.min(a[i],a[j]),c=Math.max(a[i],a[j]);
   const v=rail===0?b<=x&&x<=c:b<x&&x<c;
   return m|(((x&1)^Number(v))<<l);
 },0));
 const sig=a.map((_,i)=>R.reduce((m,x,j)=>m|((x>>i&1)<<j),0));
 let basis=[];
 for(let q of [1023,...R]){
   for(const x of basis)q=Math.min(q,q^x);
   if(q)basis.push(q);
 }
 if(basis.length!==10||new Set(sig).size!==10)throw Error("baseline rank or signatures");
}
function depth(e,max){
const U=1023,mem=new Map();
function rec(T,k){
let a=0;for(const x of T)a|=x;
if(!(a&(a-1)))return true;
if(!k)return false;
let bound=0;
for(let j=0;j<T.length;j++){let q=0,c=1;for(let h=0;h<=Math.min(e-j,k);h++){q+=c;c=c*(k-h)/(h+1);}for(let x=T[j];x;x&=x-1)bound+=q;}
if(bound>2**k)return false;
const key=T.concat(k).join();if(mem.has(key))return mem.get(key);
for(let j=1;j<10;j++){
const p=(1<<j)-1,q=U^p;
const u=T.map((x,i)=>(x&p)|((T[i-1]??0)&q)),v=T.map((x,i)=>(x&q)|((T[i-1]??0)&p));
if(rec(u,k-1)&&rec(v,k-1)){mem.set(key,true);return true;}
}
mem.set(key,false);return false;
}
return rec([U,...Array(e).fill(0)],max);}
if(depth(1,6)||!depth(1,7)||depth(2,9)||!depth(2,10))throw Error("threshold budget");
```
