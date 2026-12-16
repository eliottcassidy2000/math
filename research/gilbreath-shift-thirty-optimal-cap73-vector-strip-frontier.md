# Stripping the optimal 73-wheel vectors: stride versus surviving sites

Keep the two *displayed* cap-73 residue vectors from the [joint target/full-window optimum](https://github.com/eliottcassidy2000/math/blob/1720cc7e66f2fa2d288b707f64841aabf0851452/research/gilbreath-shift-thirty-joint-23-target-global-coverage.md). Allow primes to be dropped, but do not change the assigned residues on retained primes. This is an exact intermediate problem between keeping the whole wheel and constructing a [new nine-prime target bank](https://github.com/eliottcassidy2000/math/blob/6b4d90cb7555e51f0cf9282d9707ec071698662e/research/gilbreath-shift-thirty-two-near-miss-shorter-stride-nine-prime-banks.md).

In the displayed eleven-endpoint vector, 15 primes are individually forced by at least one private target. In the twelve-endpoint vector, 13 primes are forced. These mandatory cores already cover all 23 targets, leaving exactly 32 and 128 target-preserving subwheels. Minimizing unmatched interior positions for each count of retained primes gives:

| Retained primes | 11 endpoints | 12 endpoints |
|---:|---:|---:|
|13|—|158|
|14|—|95|
|15|144|76|
|16|82|69|
|17|64|63|
|18|55|59|
|19|51|56|
|20|47|53|

The 19-prime best drops 71 on the eleven-endpoint side, leaving four more sites, or drops 67 on the twelve-endpoint side, leaving three more sites. This divides the search stride by the dropped prime without changing the protected endpoints or the 23-site guarantee. It also shows why one cannot obtain a nine-prime bank by deleting from these particular physical vectors; new assignments are essential.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335,365],
H=[32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300],
P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73],
R=[[1,1,3,1,3,9,18,19,8,14,20,12,11,32,35,34,50,17,39,63],
[1,1,3,10,12,4,18,14,9,23,33,36,42,8,29,47,44,48,24,20]];
const pc=x=>x?1+pc(x&(x-1)):0;
for(let n=11;n<=12;n++){
 const r=R[n-11], mask=h=>P.reduce((m,p,j)=>m|(h%p===r[j]?1<<j:0),0);
 if(E.slice(0,n).some(mask))throw Error("protected endpoint");
 const target=H.map(mask), core=target.reduce((s,m)=>pc(m)===1?s|m:s,0);
 const I=Array.from({length:E[n-1]-1},(_,i)=>i+1).filter(x=>!E.slice(0,n).includes(x)).map(mask),
       spare=((1<<20)-1)^core, best=Array(21).fill(Infinity);
 let count=0;
 for(let s=spare;;s=(s-1)&spare){
  const v=s|core,k=pc(v);if(target.every(m=>m&v)){count++;best[k]=Math.min(best[k],I.filter(m=>!(m&v)).length);}
  if(!s)break;
 }
 if(count!==(n===11?32:128)||best.slice(pc(core)).join()!==(n===11?"144,82,64,55,51,47":"158,95,76,69,63,59,56,53"))throw Error("frontier");
}
```
