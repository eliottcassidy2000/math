# A universal 32-phase cubic repair needs span five

The [marked Frobenius slice repair](https://github.com/eliottcassidy2000/math/blob/ec8e3879bf2e79c6ac2f3d900fc063b1389c6973/research/lonely-runner-kleene-frobenius-slice-repair.md) lifts a short phase shift (0,a,b) to the physical stride D=n/H. At H=32 the universal span is **five short phase steps**, and the two shortest patterns are (0,2,5) and (0,3,5). Both work at every odd prime in the H=32 regime and every wider dyadic clock in that regime. In the chart 1<=a<b<=15 there are 24 universal representatives:
```
(1,7) (1,10) (2,5) (2,6) (2,8) (2,10) (2,12) (2,13)
(3,5) (3,14) (4,6) (4,14) (6,7) (6,8) (6,14) (6,15)
(8,10) (8,14) (9,10) (9,15) (10,12) (10,14) (11,13) (11,14)
```
These are chart representatives, not counts modulo all symmetries. A single obstruction proves the span lower bound: mod 97 at root 69 take the signed half-mask 496 (plus indices 4,5,6,7,8). It kills the singleton and every (0,a,b) with b<=4. Any translate of a cubic multiplies the root evaluation by a unit, and repeating this slice at all D addresses transfers the obstruction to all widths in this regime. This is recovery with a chosen **translate pattern**, not a claim about a lonely-time margin or the number of individual probes needed.

### Exact finite check

Compute the norm of each first-half polynomial in Z[X]/(X^16+1), recursively replacing E(X²)+X O(X²) by E(X)²-X O(X)² in the next half-size ring. Every odd prime loss divides the corresponding integral norm. The largest raw norm is 2,311,094,272. Its union of odd prime divisors over the 65,536 masks has 70 members. At H=32, 17 is excluded because its short clock is 16. Split primes are 1 mod 32; the only nonsplit norms to consider are 31 and 127, where the primitive factors are X²-tX+1. At widths n>32, use only primes with v2(q-1)=5 (q=p or p² as in the slice theorem); the list of universal representatives is unchanged even on this narrower set. The separate [97² defect](https://github.com/eliottcassidy2000/math/blob/a7a661e4d5848da60da896ccbcb7e015233270ef/research/lonely-runner-32-phase-97-square-hidden-defect-law.md) does not prevent repair: a cubic nonzero mod 97 is a unit at the entire lifted block.

```js
const pp=(x,n,p)=>{let y=1;while(n){if(n&1)y=y*x%p;x=x*x%p;n>>=1;}return y;};
const mod=(x,p)=>(x%p+p)%p;
const bits=m=>Array.from({length:16},(_,i)=>(m>>i&1)?1:-1);
function norm(A){
 if(A.length===1)return A[0]<0n?-A[0]:A[0];
 const M=A.length/2,B=Array(M).fill(0n);
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){
   let k=i+j;B[k%M]+=(k<M?1n:-1n)*A[2*i]*A[2*j];
   k++;B[k%M]-=(k<M?1n:-1n)*A[2*i+1]*A[2*j+1];
 }
 return norm(B);
}
const N=Array.from({length:65536},(_,m)=>Number(norm(bits(m).map(BigInt))));
if(N.some(v=>!v||!Number.isSafeInteger(v))||Math.max(...N)!==2311094272)throw Error("norm");
const P=new Set();
for(let v of new Set(N)){
 while(v%2===0)v/=2;
 for(let d=3;d*d<=v;d+=2)if(v%d===0){P.add(d);while(v%d===0)v/=d;}
 if(v>1)P.add(v);
}
if(P.size!==70||!P.delete(17))throw Error("primes");
const pats=[];for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)pats.push([a,b]);
const lost=new Set(),wide=new Set();let nec=0;
for(const p of P){
 const roots=[];
 if(p%32===1){let z=2;while(pp(z,16,p)!==p-1)z++;for(let j=1;j<32;j+=2)roots.push({z:pp(z,j,p)});}
 else {
  if(p!==31&&p!==127)throw Error("nonsplit");
  for(let t=0;t<p;t++){let A=2,B=t;for(let j=1;j<16;j++)[A,B]=[B,mod(t*B-A,p)];
    if(B===p-2)roots.push({t});}
 }
 for(const {z,t} of roots){
  const w=[];let A=1,B=0;
  for(let j=0;j<16;j++){w.push([A,B]);if(z!==undefined)A=A*z%p;else [A,B]=[mod(-B,p),mod(A+t*B,p)];}
  for(let m=0;m<65536;m++)if(N[m]%p===0){
   const f=bits(m);f.push(...f.map(x=>-x));
   const zero=(a,b)=>{let x=0,y=0;for(let j=0;j<16;j++){const u=f[j]*f[(j+a)&31]*f[(j+b)&31];x+=u*w[j][0];y+=u*w[j][1];}return x%p===0&&y%p===0;};
   if(!zero(0,0))continue;
   pats.forEach(([a,b],i)=>{if(zero(a,b)){
    lost.add(i);if(p%64===33||p%32===15)wide.add(i);
    if(p===97&&z===69&&m===496&&b<=4)nec++;
   }});
  }
 }
}
const result=pats.filter((_,i)=>!lost.has(i));
if(nec!==6||result.length!==24||JSON.stringify(result)!==JSON.stringify(pats.filter((_,i)=>!wide.has(i))))throw Error("result");
console.log(result);
```
