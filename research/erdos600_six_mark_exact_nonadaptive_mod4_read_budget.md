# Six marks: exact nonadaptive modulo-four budgets

The [odd-cycle complement rule](https://github.com/eliottcassidy2000/each-problem/commit/8ae782299b358e6e3c66af170951f8d04d901976) starts after both complete parity banks are already available. Here the budget counts whole individual raw readings mod 4, starting from no parity data. For a binary histogram on the ten unordered balanced splits of six named labels, the exact minimum numbers of **fixed individual** readings are:

* **Seven** if either pair-cut or affine-plane readings can be selected.
* **Nine** if only pair-cut readings are allowed.
* No number suffices for affine-plane readings alone.

A pair-cut reads the sum of the weights on splits separating its pair of marks. An affine-plane reading is the sum over the four splits crossing all three edges of a named perfect matching. A single reading returns the corresponding integer count mod 4. These minima do not price adaptive reading or reading weighted aggregates directly, and they assume actual binary weights, not arbitrary signed integers.

## Witness banks and finite lower bounds

Use labels 0,…,5. A seven-read bank takes pair cuts 01, 24, 35 and matching reads
```
02|15|34, 02|13|45, 04|15|23, 05|12|34.
```
A nine-cut bank takes 01, 02, 03, 04, 12, 13, 14, 23, 25. The replay below checks that each has 1024 different answers on the 1024 histograms. The lower bounds are finite census results: every one of the 593,775 six-element subbanks of the 30 mixed rows fails, as does every one of the 6,435 eight-cut subbanks. Smaller banks can be padded, so are also excluded. Among the 5,005 nine-cut banks exactly 540 work. Repetition cannot improve a fixed bank. Plane-only failure requires no census: zero and all-ones give identical plane totals modulo four because each plane has four entries.

## Exact replay

```js
const V=[0,1,2,3,4,5], cuts=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)cuts.push([i,j]);
const pop=t=>{let n=0;while(t){t&=t-1;n++;}return n;};
const splits=Array.from({length:32},(_,i)=>2*i+1).filter(x=>pop(x)===3);
function match(A){
 if(!A.length)return [[]];
 return A.slice(1).flatMap(y=>match(A.filter(x=>x!==A[0]&&x!==y)).map(B=>[[A[0],y],...B]));
}
const M=match(V),cross=(x,[u,v])=>((x>>u)^(x>>v))&1;
const rowMasks=cuts.map(e=>splits.reduce((s,x,i)=>s|(cross(x,e)<<i),0))
 .concat(M.map(A=>splits.reduce((s,x,i)=>s|(Number(A.every(e=>cross(x,e)))<<i),0)));
const vals=rowMasks.map(a=>Uint8Array.from({length:1024},(_,x)=>pop(a&x)%4));
const seen=new Uint32Array(4**9);let stamp=0;
function injective(bank){
 const tag=++stamp;
 for(let x=0;x<1024;x++){
   let word=0;
   for(const i of bank)word=word*4+vals[i][x];
   if(seen[word]===tag)return false;
   seen[word]=tag;
 }
 return true;
}
function census(n,k){
 let total=0,yes=0;
 function go(lo,bank){
   if(bank.length===n){total++;yes+=Number(injective(bank));return;}
   for(let i=lo;i<=k-(n-bank.length);i++)go(i+1,bank.concat(i));
 }
 go(0,[]);return [total,yes];
}
if(!injective([0,10,13,18,20,26,27]))throw Error("mixed witness");
if(!injective([0,1,2,3,5,6,7,9,11]))throw Error("cut witness");
if(String(census(6,30))!=="593775,0")throw Error("six mixed");
if(String(census(8,15))!=="6435,0")throw Error("eight cuts");
if(String(census(9,15))!=="5005,540")throw Error("nine cuts");
```

An equivalent collision audit works on signed differences in {−1,0,1}^10: if d is their binary support, a collision at a selected bank A requires A d=0 mod 2 and the congruence A b=A d/2 mod 2 for a binary b supported inside d; the signs are d−2b. This explains why neither ordinary rank nor a mod-two rank count determines the raw modulo-four budget.
