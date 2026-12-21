# Four-shore wheel: raw cap 101, literal binary cap 98

Extend [Hadamard's three-shore CRT test](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md) to four labels a_i in {0,1,2,3}, with increasing half-offsets t*i+a_i for integer t≥4. Every tested prime is active (does not divide t), and the physical primes, if any, exceed all tested primes. Phase only shifts the periodic index, since t is invertible on the wheel.

Tested primes | Blocked classes | Raw width | Nonzero literal binary width
---|---:|---:|---:
3,5,7,11 | 52 of 1155 | 101 | 98
5,7,11,13 | 24 of 5005 | 4006 | 2252

In the first wheel the raw maximum occurs at residues ±68, ±173, ±317, ±422, ±488, ±562, and the binary maximum only at ±34. In the second the corresponding slope residues are ±1434 and ±731.

At 5,7,11,13, each of the four primes must forbid one different label, giving 4!=24 blocked CRT classes. At 3, labels 0 and 3 coincide. If 3 forbids just 1 or 2, the other three primes assign the remaining colors in 2·3!=12 ways. If it forbids both 0 and 3, three named assignments cover 1 and 2 in 4³−2·3³+2³=18 ways. Allow exactly one other prime to forbid no named label and the count increases by 2[(5−4)+(7−4)+(11−4)]=22. Total 52. A unit slope dilates these fixed classes by its inverse; an arbitrary phase translates them.

At slope residue 34 mod 1155, phase-zero wheel index 478 starts this verified 98-label word, with all four colors and 47 ones in the literal third row:
```
02200233232233113233232212133113233113232212113233232212110102200233200233110100233232233100133112
```
For a conditional prime lift choose a positive t congruent to 34 mod 1155 and divisible by every other odd prime ≤98. These other primes, all ≥13, see at most four residues. Larger primes cannot be exhausted. Fix the phase at the four active primes, then give each skipped odd position an independent fresh guard prime larger than the whole span. The selected affine forms remain admissible on the CRT progression, so Dickson would give actual consecutive primes. The 2252-site example for the other wheel uses all four colors but cannot lift at unit scale: if 3 divides t, all three residues occur; if not, 3,5,7,11 are all active and impose the 98-site limit.

## Exact replay

The third difference of the physical increasing tape depends on its last four labels and is abs(abs(d−2c+b)−abs(c−2b+a)). At each site keep the longest suffix for each last-three-label state and flag for whether a 1 has occurred. Shorter suffixes with the same state and flag have identical futures. Insert all allowed three-letter suffixes as fresh starts. The following uses the raw cap to skip only runs too short to tie or improve the incumbent.
```js
function wheel(P){
 const M=P.reduce((a,b)=>a*b), gcd=(a,b)=>b?gcd(b,a%b):a;
 const A=(i,s)=>[0,1,2,3].filter(a=>P.every(p=>(s*i+a)%p));
 const B=Array.from({length:M},(_,i)=>i).filter(i=>!A(i,1).length);
 const schedules=[];
 for(let inv=1;inv<M;inv++)if(gcd(inv,M)===1){
  let s=1;while(s*inv%M!==1)s++;
  const C=B.map(i=>i*inv%M).sort((a,b)=>a-b);
  const runs=C.map((v,j)=>[(C[(j+1)%C.length]-v+M)%M-1,(v+1)%M]).sort((a,b)=>b[0]-a[0]);
  schedules.push([s,runs[0][0],runs]);
 }
 schedules.sort((a,b)=>b[1]-a[1]);
 const raw=schedules[0][1],rawSlopes=schedules.filter(x=>x[1]===raw).map(x=>x[0]);
 const trans=Array.from({length:64},(_,v)=>[0,1,2,3].map(d=>{
  const a=v>>4,b=v>>2&3,c=v&3;
  return Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));
 }));
 let best=0,slopes=[];
 for(const [s,bound,runs] of schedules){
  if(bound<best)break;
  const colors=Array.from({length:M},(_,i)=>A(i,s));
  let ans=0;
  for(const [n,j] of runs){
   if(n<best)break;
   let X=new Int32Array(128),Y=new Int32Array(128);
   for(let h=2;h<n;h++){
    Y.fill(0);
    const F=colors[(j+h)%M];
    for(let q=0;q<128;q++)if(X[q])for(const d of F){
     const v=q&63,z=trans[v][d];if(z>1)continue;
     const w=4*(v&15)+d+64*(q>=64||z===1);
     Y[w]=Math.max(Y[w],X[q]+1);if(w>=64)ans=Math.max(ans,Y[w]);
    }
    for(const a of colors[(j+h-2)%M])for(const b of colors[(j+h-1)%M])
     for(const d of F){let v=16*a+4*b+d;Y[v]=Math.max(3,Y[v]);}
    [X,Y]=[Y,X];
   }
  }
  if(ans>best){best=ans;slopes=[];}if(ans===best)slopes.push(s);
 }
 return {blocked:B.length,raw,rawSlopes,best,slopes};
}
console.log(wheel([3,5,7,11]),wheel([5,7,11,13]));
```
This concerns affine carriers away from the prime-2 wall, not Gilbreath's conjecture.
