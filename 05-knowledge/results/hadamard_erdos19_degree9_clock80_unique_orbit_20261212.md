# Every optimal 80-clock ruler is the same Bose–Chowla orbit

Extend [the 80-clock minimum](https://github.com/eliottcassidy2000/math/commit/a60cc63d3aa162946552b2eeb1876fbd1ececbed) and Euler's two-defect repair from the 74-clock. **All nine-mark cyclic Sidon sets in Z/80 are affinely equivalent.** In particular every optimal repair lands in the same relative difference set, whose absent nonzero differences are the order-eight subgroup minus zero. This conclusion is exhaustive, not an assumption that an optimal set must originally come from a finite field.

An arbitrary set on this clock has 72 distinct ordered nonzero differences and can miss only seven of the 79 nonzero residues. Since 32 residues are units, one difference is a unit. Translate and multiply by a unit to make that ordered pair 0,1, then enumerate the remaining marks in increasing order. This does not assume the missing differences are a subgroup.

The exact search visits 561,084 accepted non-root prefixes and finds eight completed normalized sets. Every one maps under an affine unit change to
```
D = {0,1,3,9,22,27,34,38,66}.
```
A direct difference scan shows the seven missing nonzero residues are 10,20,…,70. Since Bose–Chowla supplies a nine-mark example mod 9²−1, it is necessarily the same affine class as D, as is the repaired 74-clock output.

The full affine stabilizer of D has order four: (u,t)=(1,0),(3,0),(9,0),(27,0), with mark orbits {0}, {1,3,9,27}, and {22,34,38,66}. Thus there are 80 φ(80)/4=640 distinct labelled sets on the clock. The multiplier generator 3 is the prime-field Frobenius on field logarithms (the existence proof uses F_81), but the orbit census does not require expressing D in that representation.

## Exact replay

```js
const L=80, K=9, out=[];
let nodes=0;
const units=Array.from({length:L},(_,i)=>i).filter(i=>i%2 && i%5);
function extend(A,lo,hi,j){
 if(A.length===K){out.push(A);return;}
 for(;j<=L-(K-A.length);j++){
  let u=lo,v=hi,ok=true;
  for(const a of A){
   const h=Math.min(j-a,L-j+a);
   if(h===40){ok=false;break;}
   const b=1<<(h<32?h:h-32);
   if(h<32){if(u&b){ok=false;break;}u|=b;}
   else{if(v&b){ok=false;break;}v|=b;}
  }
  if(ok){nodes++;extend([...A,j],u,v,j+1);}
 }
}
const mod=x=>(x%L+L)%L;
const key=A=>A.slice().sort((a,b)=>a-b).map(x=>String(x).padStart(2,"0")).join(",");
function canonical(A){
 return units.flatMap(u=>A.map(a=>key(A.map(x=>mod(u*(x-a)))))).sort()[0];
}
extend([0,1],2,0,2);
const D=[0,1,3,9,22,27,34,38,66];
if(nodes!==561084 || out.length!==8 || out.some(A=>canonical(A)!==key(D)))throw Error("orbit");
const taken=new Set(D.flatMap(a=>D.map(b=>mod(a-b))));
const missing=Array.from({length:79},(_,i)=>i+1).filter(i=>!taken.has(i));
if(missing.join()!=[10,20,30,40,50,60,70].join())throw Error("missing");
let stabilizer=[];
for(const u of units)for(let t=0;t<L;t++)
 if(D.every(x=>D.includes(mod(u*x+t))))stabilizer.push([u,t]);
if(JSON.stringify(stabilizer)!=="[[1,0],[3,0],[9,0],[27,0]]")throw Error("stabilizer");
```

This is uniqueness for the first attainable even circulant bank of degree nine. It does not say that larger clocks, or all non-circulant contact graphs with the same parameters, have only one form.
