# Fixed endpoint: the smallest wheel is still forced, one square at a time

In the [eight-gap span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md), require the full span exactly, so the eighth site is the actual eighth next prime, not merely at most that prime. There are 1,165 early surviving tapes with the {3,5,7} wheel, rather than 1,521 under the inequality. All pass.

The stronger endpoint requirement does not replace even one of the three guards. In fact **every successful prime wheel of any size must include 3, 5, and 7** on this early panel. Each guard has a witness where every future site is prime except for its square. Therefore no test for divisibility by any *other* prime can detect the bad completion. The initial prefix and exact terminal prime both agree with the data.

| Necessary guard | Old endpoint | Hypothetical half-gaps | Sole composite | Actual eighth endpoint | Bad normalized height |
|---|---:|---|---:|---:|---|
| 3 | 3 | 1,1,1,1,1,3,2,3 | 9 | 29 | 2 at append 6 |
| 5 | 3 | 1,1,3,2,1,2,1,2 | 25 | 29 | 2 at append 3 |
| 7 | 19 | 5,1,3,2,1,2,1,2 | 49 | 53 | 2 at append 1 |

As usual the wheel allows a site equal to the testing prime itself. These are hypothetical nonconsecutive tapes. They establish universal minimality within divisibility wheels for this finite, endpoint-conditioned problem, not minimality among other kinds of raw-data certificates.

```js
const s=new Uint8Array(400),P=[];
for(let i=2;i*i<s.length;i++)if(!s[i])for(let j=i*i;j<s.length;j+=i)s[j]=1;
for(let i=3;i<s.length;i+=2)if(!s[i])P.push(i);
function step(d,x){let e=[x];for(let y of d){x=Math.abs(x-y);e.push(x);}return e;}
const old=[[]];for(let n=1;n<=44;n++)old.push(step(old[n-1],(P[n]-P[n-1])/2));
let count=0;
for(let n=0;n<=44;n++){
 const p=P[n],S=(P[n+8]-p)/2,A=[];
 for(let x=1;x<S;x++)if([3,5,7].every(q=>p+2*x===q||(p+2*x)%q))A.push(x);
 function visit(d,k,j,last){
  if(k===7){if(step(d,S-last).at(-1)>1)throw Error("endpoint");count++;return;}
  for(let i=j;i<=A.length-7+k;i++){
   const e=step(d,A[i]-last);if(e.at(-1)>1)throw Error("interior");
   visit(e,k+1,i+1,A[i]);
  }
 }
 visit(old[n],0,0,0);
}
if(count!==1165)throw Error("count");
for(const [q,n,W,at] of [[3,0,[1,1,1,1,1,3,2,3],6],[5,0,[1,1,3,2,1,2,1,2],3],[7,6,[5,1,3,2,1,2,1,2],1]]){
 let p=P[n],d=old[n],seen=[],bad=0;
 for(let i=0;i<W.length;i++){
  p+=2*W[i];if(s[p])seen.push(p);d=step(d,W[i]);if(!bad&&d.at(-1)>1)bad=i+1;
 }
 if(p!==P[n+8]||seen.join()!==String(q*q)||bad!==at)throw Error("guard");
}
```
