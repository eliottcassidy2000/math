# The full high plateau lasts 38 gaps at cap 72 under the 11-wheel

The [zero-alternating cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-zero-alternating-plateau-first-wheel-cycle.md) at cap 72 survives the 3·5·7 wheel but not the 11 test. Its cutoff is not the full plateau cutoff. Allowing **all** first-row height pairs and both phases, the exact maximum at cap 72 on the 3·5·7·11 wheel is **38 half-gaps**. An optimizer does not use either of the two named repeatable height pairs: its first row alternates **6,51**, with constant second row 45. On the smaller 3·5·7 wheel the corresponding maximum at cap 71 is exactly **40**.

Here a wheel window asks only that every endpoint avoid the listed odd primes. For actual consecutive primes starting above 11 these are necessary conditions; no prime realization of either extremal word is asserted.

## State proof

Let C be the allowed cap, and suppose the constant second difference is c≥C/2. Consecutive first differences differ by ±c. Two moves in the same direction are impossible because all first differences lie in [0,C−1]; so the heights alternate a,a+c. For a fixed a,c use states (g,t,r), the current half-gap g, phase t assigning the next change a+tc, and the endpoint residue r **before** reading g. The current gap is legal iff r+2g is a unit modulo W. A legal successor is (g±(a+tc),1−t,r+2g mod W), if that half-gap remains in range. The state graph therefore recognizes exactly the wheel windows: edges preserve both the unsigned update and the named phase, and a legal last gap may stop without a successor.

The replay even allows c below C/2 provided every gap is at most min(C,2c). This is a harmless enlargement for the upper bounds, and both displayed maximizers satisfy c≥C/2. For each (a,c), recursion on the finite graph detects a directed cycle or gives the exact maximum legal gap count, including the last legal gap. The witness itself gives the reverse inequality.

For W=1155 the word starts from residue 163, has span 2808 in prime units, and reads
     
    18,12,63,69,18,12,63,57,6,12,63,69,18,12,63,69,18,12,63,
    57,6,12,63,69,18,12,63,57,6,12,63,57,6,12,63,69,18,24.

It is replenished by choosing different signs on successive moves, which is why testing only the stranded four-letter cycles misses the worst case.

## Replay

```js
function solve(W,C){
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 const R=Array.from({length:W},(_,r)=>r).filter(r=>gcd(r,W)===1), q=R.length;
 const I=new Int32Array(W).fill(-1);R.forEach((r,i)=>I[r]=i);
 const shift=Array.from({length:C+1},(_,g)=>R.map(r=>I[(r+2*g)%W]));
 const seen=new Uint8Array(2*C*q), val=new Int32Array(2*C*q), nxt=new Int32Array(2*C*q);
 let best=0, result=null;
 function decode(j){const v=Math.floor(j/q);return [1+(v>>1),v&1,R[j%q]]}
 for(let c=1;c<C;c++)for(let a=0,H=Math.min(C,2*c);a+c<H;a++){
 let n=2*H*q;seen.fill(0,0,n);
 function visit(i){
  if(seen[i]===1)return -1;
  if(seen[i]===2)return val[i];
  seen[i]=1;nxt[i]=-1;
  const b=Math.floor(i/q), t=b&1,g=1+(b>>1), r=shift[g][i%q],d=a+t*c;
  let z=r<0?0:1;
  if(r>=0)for(let sg=-1;sg<=1;sg+=2){const k=g+sg*d;if(k<1||k>H)continue;
   const j=(2*(k-1)+1-t)*q+r,v=visit(j);if(v<0)return -1;
   if(1+v>z){z=1+v;nxt[i]=j;}
  }
  seen[i]=2;return val[i]=z;
 }
 for(let i=0;i<n;i++){const z=visit(i);if(z<0)return {infinite:true,a,c};
 if(z>best){best=z;let tape=[];for(let j=i,steps=0;steps<z;steps++,j=nxt[j])tape.push(decode(j));result={a,c,tape};}}
 }
 return {best,...result};
}
const A=solve(105,71), B=solve(1155,72);
if(A.best!==40 || B.best!==38 || B.a!==6 || B.c!==45)throw Error('cutoff');
if(B.tape.reduce((s,x)=>s+2*x[0],0)!==2808)throw Error('span');
console.log(A,B);
```

This gives an all-height wheel cutoff for a narrow depth-two shape, not an all-height conclusion for the leading Gilbreath boundary.
