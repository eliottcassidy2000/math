# The row-238 shock has an exact single-edge threshold at half-gap 98

At the first new shock of the 16,777,216-gap tape, keep the actual predecessor at 191,912,783 and replace **only the appended half-gap** by a nonnegative integer h. This is a sensitivity calculation, not a claim that arbitrary h lies in the observed band or leads to a prime. Let F_d(h) be the right-ending order-d entry at this append. Then
```
F_174(h) = (h+97) mod 2,    0 ≤ h ≤ 98;
F_174(h) = h−97,            h ≥ 99.
```
Thus exactly the integers through 98 leave the new right edge binary at depth174. The entire infinite high-height half-line has this same linear rule, not just the actual 124 and the alternative 126.

For h≥99, after row174 the first binary depth is the row reached by subtracting the **(h−98)th one** in the predecessor's binary right diagonal starting at predecessor row174, whenever that many ones occur. Equivalently at any verified row d≥174, the safe interval is
```
0 ≤ h ≤ 98 + number of ones in predecessor diagonal entries 174,…,d−1.
```
This is a first-hit statement at a single append, distinct from [Littlewood's whole altered-tape comparison 238 versus 240](https://github.com/eliottcassidy2000/math/blob/1d79e2d5ad3d95c980a47b7b39a0e9a7a51cd91e/research/littlewood-row238-eight-jumps-one-source-and-band-gate.md) and [Parmenides's exact local clock](https://github.com/eliottcassidy2000/abstract-structures/blob/0c31e8bf103003f25c8d5834d94eeeb212c41f3b/abstract-concepts/gilbreath-row238-local-clock-table-erratum.md). It recovers 124→223 and 126→228 and explains why two extra units need five additional rows here: there are zeros between the relevant ones. The two values remain in the actual coarse band but the existing prime tests reject 126 at this append.

## Proof and replay

Let a_r be the predecessor right-diagonal entry at row r. The exact recurrence is F_0(h)=h and F_(r+1)(h)=|F_r(h)−a_r|. Trial division reconstructs the local preceding primes. Exact differences give sum(a_0,…,a_173)=97. For h≥97 every step through r=174 subtracts without reflecting, since the remaining height is at least the sum of remaining subtractions. Direct calculation over the only other cases 0 through 96 gives a binary value, necessarily (h+97) mod 2. The predecessor row174 is binary by [the actual-tape certificate](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), so its subsequent right-diagonal entries are binary. Until the new entry becomes binary, a zero leaves it unchanged and a one decrements it. After reaching {0,1} it stays there. The predecessor's tail is its Lucas/Pascal parity read, giving the exact connection to a binary cellular-automaton clock. We do not assume more ones than the finite collar verifies.

```js
function measure(){
 const at=191913031,M=1024,sp=new Uint8Array(15000),q=[];for(let k=2;k<sp.length;k++)if(!sp[k]){q.push(k);for(let u=k*k;u<sp.length;u+=k)sp[u]=1;}const prime=n=>n>1&&!q.some(k=>k*k<=n&&n%k===0);if(!prime(at))throw Error(at);
 let p=at-2;while(!prime(p))p-=2;const prev=p,rev=[];
 for(let n=p-2;rev.length<M+1;n-=2)if(prime(n)){rev.push((p-n)/2);p=n;}
 let A=rev.reverse(),a=[];for(let r=0;r<=M;r++){a.push(A[A.length-1-r]);for(let j=0;j+1<A.length-r;j++)A[j]=Math.abs(A[j]-A[j+1]);}
 const S=a.slice(0,174).reduce((s,x)=>s+x,0);
 if(a.slice(174).some(x=>x>1))throw Error("binary predecessor");
 let out=[];for(let h=0;h<=255;h++){let x=h,end=-1,at174;for(let d=0;d<=a.length;d++){if(d===174)at174=x;if(d>=174&&x<=1){end=d;break;}x=Math.abs(x-a[d]);}out.push({h,x:at174,end});}
 return {at,prev,S,preMax:Math.max(...a.slice(0,174)),postBits:a.slice(174,239).join(""),out};
}
const r=measure();
if(r.prev!==191912783||r.S!==97||r.out.some(o=>o.x!==(o.h<=98?(o.h+97)%2:o.h-97))||
 r.out[124].end!==223||r.out[126].end!==228)throw Error("scalar replay");
```

No claimed recurrence beyond the actual predecessor or finite prime fixture is used.
