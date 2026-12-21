# Sharp two-million edge: minimum pooled clocks with circular read error

**FINITE-EXACT for error radii 0 through 8.** Use the [same feasible grid](https://github.com/eliottcassidy2000/math/blob/cd819b077f2dc5417fe7111fa09c5b3ac1c7e30c/research/cauchy-gilbreath-two-million-sharp-edge-two-magnitude-marks.md) as the zero-error joint comparison independently [given by Riemann](https://github.com/eliottcassidy2000/math/blob/82cabb9145023969f5b5fd94072463957a6677e2/research/riemann-gilbreath-two-million-joint-linear-mark.md). Normalize the two old driver heights to A=a/2 and B=(b−1)/2. Let one pooled report give uA+vB modulo m, with cyclic error at most e integer units. To certify the observed (A,B)=(3,0), accept every report within cyclic distance e of its predicted residue, and require no unsafe grid point to be accepted under any error of size e. This is equivalent to requiring cyclic separation at least 2e+1 from every unsafe point. There are no assumptions on the error sign.

The least possible modulus is
```
e          0    1    2    3    4    5     6     7     8
m         10   27   43   59   75   91   107   123   139
```
For e≥1 the formula **m=16e+11, u=4e+3, v=3e+2** gives a valid upper bound for all e. Minimality above 8 is not claimed. This is an arithmetic noisy-report model, not arbitrary substitution noise and not a count of raw physical observations. The same empirical caps remain necessary.

The code enumerates all coefficients and smaller moduli, then verifies the all-e formula without sampling an unbounded set: for each unsafe offset (i,j) relative to (3,0), each relevant difference u·i+v·j−km is affine in e. At e=1 it has magnitude at least 3 and the same sign as its slope, whose magnitude is at least 2. The tested k in {−1,0,1,2} suffice, since u·i+v·j always lies strictly between −m and 2m. It follows that all unsafe differences have magnitude at least 2e+1.

```js
const good=new Set(["2,1","3,0","3,1","4,1","6,1"]);
const bad=Array.from({length:7},(_,a)=>[0,1,2].map(b=>[a,b])).flat()
 .filter(w=>!good.has(w.join())).map(([a,b])=>[a-3,b]);
const mod=(x,m)=>(x%m+m)%m;
const passes=(e,m,u,v)=>bad.every(([i,j])=>{
 const r=mod(u*i+v*j,m);return Math.min(r,m-r)>2*e;
});
function min(e){
 for(let m=1;m<=16*e+11;m++)
  for(let u=0;u<m;u++)for(let v=0;v<m;v++)if(passes(e,m,u,v))return m;
 throw Error("no modulus");
}
const ans=Array.from({length:9},(_,e)=>min(e));
if(ans.join()!=="10,27,43,59,75,91,107,123,139")throw Error("clock");
for(const [i,j] of bad)for(const k of [-1,0,1,2]){
 const s=4*i+3*j-16*k,c=3*i+2*j-11*k;
 if(Math.abs(s)<2||Math.abs(s+c)<3||Math.sign(s)!==Math.sign(s+c))throw Error("slope");
}
```

Both named heights are used by the pooled report. No general prime renewal or cap theorem follows.
