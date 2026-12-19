# Compact eight-hole Gilbreath conflict with 29- and 31-wheel lifts

Keep Parmenides's [eight named holes and mod-97 shifts](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md) in the same five unchanged tapes (A,c,A,C,C). The start vector
```
0, 20369664923735496, 29286062738352420, 29478589149041158, 47762856451602418
```
gives a genuine eight-hole conflict at 97, no other prime obstruction, and start spread **47,762,856,451,602,418**. This improves the [41-wheel lift](https://github.com/eliottcassidy2000/math/blob/2e8f0a4659dcfb5b0ca42bf920eec70616941785/research/riemann-gilbreath-eight-hole-conflict-shorter-lift.md) by a factor of about 79.5. It is the smallest spread in the specified **31-wheel class**, not a claim of global minimality.

## A smaller exact 29-wheel lift

Keep the same digits at 97, but preserve the original starts only through prime 29. The same ordered search gives an even shorter vector:
```
0, 5705464718310726, 7640882386347210, 13086715593783958, 18361031492285608
```
The spread is **18,361,031,492,285,608**, about 207 times smaller than the 41-wheel lift. The progression step is 627560243310; the last start is its representative 501453764938 plus 29257 steps. The bounded search rejected every earlier last start in this 29-wheel class, with the same 300-separation condition. The direct residue check finds no offending prime except 97.

## Fixed digits and free digits

Exactly retain the original start digits at all primes through 31; also retain the special shifts (0,56,22,8,64) at 97. Thus each of the four starts ranges independently over an arithmetic progression of step **19,454,367,542,610** (31# times 97). In tape order the representatives modulo this step, including the leading zero, are
```
0, 942106622826, 7239586724370, 5222321987008, 2384134494868
```
The final start is its representative plus 2455 steps. Order the last-start candidates by increasing size, then enumerate the first three starts within their own progressions, requiring a separation of at least 300 between adjacent starts. This matches the disjoint taped intervals here; the stated minimum is for this exact ordered class with 300 separation. For every nonfixed prime up to 243 keep the residue union of the marks **and all eight named holes**. Reject a partial choice as soon as this union fills a wheel: later blocks cannot remove residues. This exact search rejects all previous last-start candidates. Primes at most 31 already pass for the full union by the fixed digits. Above 243 the union has too few positions to fill the wheel.

At prime 97 the marks miss exactly 20,47,53,65,70,79,85,87, and the chosen holes occupy these classes one each. Dropping any hole therefore restores admissibility at 97, with all other primes still passing. This is a residue obstruction, not an occurrence in consecutive primes.

## Exact replay

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const T=[0,5,0,2,2], h=[0,2346030053736,2626695451380,4018959046228,5793662827078], s=[0,56,22,8,64],J=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const B=T.map((t,i)=>X[t].concat(J.filter(([j])=>j===i+1).map(([j,a])=>a)));
const primeMasks=P.map(p=>B.map(b=>Array.from({length:p},(_,r)=>b.reduce((m,a)=>m|1n<<BigInt((a+r)%p),0n))));
const full=P.map(p=>(1n<<BigInt(p))-1n);
function find(fix,kMax) {
 let d=P.filter(p=>p<=fix).reduce((a,p)=>a*BigInt(p),1n),M=d*97n;
 const r=h.map((a,i)=>{let v=BigInt(a)%d;while(v%97n!==BigInt(s[i]))v+=d;return v});
 const I=P.map((p,i)=>[p,i]).filter(([p])=>p>fix&&p!==97), L=I.map(([p,i])=>full[i]);
 let caches=Array.from({length:5},()=>new Map());
 const at=(j,x)=>{let C=caches[j];if(!C.has(x))C.set(x,I.map(([p,i])=>primeMasks[i][j][Number(x%BigInt(p))]));return C.get(x);};
 const safe=(u,v)=>{let z=[];for(let j=0;j<L.length;j++){let a=u[j]|v[j];if(a===L[j])return null;z.push(a);}return z;};
 let n=0;
 function rec(i,earlier,max,z){
  if(i===4)return earlier+300n<=max?[]:null;
  for(let x=r[i];x+300n<=max;x+=M)if(x>=earlier+300n){n++;let q=safe(z,at(i,x));if(q){let tail=rec(i+1,x,max,q);if(tail)return [x,...tail]}}
  return null;
 }
 for(let k=0;k<=kMax;k++){let max=r[4]+BigInt(k)*M,q=safe(at(0,0n),at(4,max));if(q){let v=rec(1,0n,max,q);if(v)return {fix,M,r,k,n,z:[0n,...v,max]};}}
 return {fix,M,r,n,kMax};
}
const q29=find(29,29257);
if(q29.k!==29257||q29.z.map(String).join()!==["0","5705464718310726","7640882386347210","13086715593783958","18361031492285608"].join())throw Error("29-wheel search minimum");
const q31=find(31,2455), expected=["0","20369664923735496","29286062738352420","29478589149041158","47762856451602418"];
if(q31.k!==2455||q31.z.map(String).join()!==expected.join())throw Error("search minimum");
for(const q of [q29,q31]){
const marks=T.flatMap((t,i)=>X[t].map(x=>q.z[i]+BigInt(x)));
const H=J.map(([j,x])=>{
 if(X[T[j-1]].includes(x)||x<1||x>=X[T[j-1]].at(-1))throw Error("not a hole");
 return q.z[j-1]+BigInt(x);
});
const missing=(A,p)=>{const r=new Set(A.map(x=>Number(x%BigInt(p))));return Array.from({length:p},(_,i)=>i).filter(i=>!r.has(i));};
if(new Set([...marks,...H]).size!==243||missing(marks,97).join()!=="20,47,53,65,70,79,85,87"||
H.map(x=>Number(x%97n)).join()!=="20,47,53,65,70,79,85,87")throw Error("97 wheel");
for(const p of P){
 if(p!==97&&!missing([...marks,...H],p).length)throw Error("additional obstruction "+p);
 for(let j=0;j<H.length;j++)if(!missing([...marks,...H.filter((_,i)=>i!==j)],p).length)throw Error("proper subset "+p);
}
}
```

The compression uses the same marked [compatibility perspective](https://github.com/eliottcassidy2000/math/blob/01c1bcfac4bdc9b6cae6fe3b34c3cd38a9c1ab26/research/nemenyi-gilbreath-isomorphic-roughness-different-phase-laws.md), but preserves the single required eight-hole conflict rather than trying to preserve every residue of the much bigger lift.
