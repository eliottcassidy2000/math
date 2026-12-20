# Two linked row-174 witnesses raise the one-erasure lower bound to twenty

[Euler's twelve adjacent witnesses](https://github.com/eliottcassidy2000/math/blob/d9c85f72ec0d735bd7435368105858b4253fceb3/research/euler-row174-adjacent-witness-one-erasure-eighteen.md) force eighteen prime tests if any whole test can be lost. That is not enough, even on a 251-gap collar around the [one anomalous ancestral half-gap](https://github.com/eliottcassidy2000/math/blob/de4f5c11c73440fc4b5ff9c5eafc20f0cf28b639/research/littlewood-gilbreath-eight-million-six-jumps-one-dominant-gap.md). Two new witnesses force **at least twenty tests** globally for this finite final-prefix target, with ceiling still at least 6,943,751. Twenty attains the fourteen-clause lower subproblem, not a robust full-prefix upper bound.

Both perturbations are balanced, leave the true raw gaps outside the displayed indices unchanged, and preserve the two-choice bands. Primes are candidates, not asserted prime except when labeled. Gap and row indices below are zero-based with first prime 3.
 
| Changed gap indices | Old → new half-gaps | Displaced prime candidates | Factor clause |
|---|---|---|---|
| 5,417,988 and 5,417,990 | (3,6) → (5,4) | 93,685,653; 93,685,671 | {3,1709,6091,1156613} |
| 5,417,992 and 5,417,995 | (9,3) → (7,5) | 93,685,717; 93,685,719; 93,685,723 (prime) | {3,163,359,1601,31228573} |

The first perturbation makes row 174 nonbinary at starts 5,417,974; 5,417,976; 5,417,980; 5,417,982; 5,417,984, to heights 3,3,2,4,4. The second makes starts 5,417,980; 5,417,982; 5,417,984 all equal 2. Neither changes the ancestral half-gap 90 itself.

To survive a lost whole test, a panel must double-hit every clause. Restrict it to the union of the original twelve clauses; it still needs at least eighteen there. The two new clauses intersect that union only at 3, and intersect each other only at 3, so each requires at least one additional test outside the old union. Every one of the old sixty minimum banks therefore fails when 3 is lost. Add 1709 and 163 to the displayed eighteen-test example to attain twenty on this subproblem at the same ceiling. [Shannon's ordinary eight-prime certificate](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) does not conflict: it assumes every selected test is available.

## Exact replay

This sieves the actual prefix, applies the two displayed edits, verifies the bands and factors, and computes all affected row-174 cells. Checking an explicit viable perturbation is sufficient for the lower bound; the discovery search is not a completeness claim about all possible linked perturbations.

```js
const N=5418300,L=93700000,S=new Uint8Array((L>>1)+1),P=new Int32Array(N+1);
let n=0;
for(let p=3;p<L&&n<=N;p+=2)if(!S[p>>1]){
 P[n++]=p;
 if(p*p<L)for(let q=p*p;q<L;q+=2*p)S[q>>1]=1;
}
if(n!==N+1)throw Error(n);
const D=174;
const band=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
function fac(n){let out=[];for(let p=2;p*p<=n;p++)if(n%p===0){
 out.push(p);while(n%p===0)n/=p;
}if(n>1)out.push(n);return out;}
function witness(i,j,d){
 const start=i-D,stop=j+D+1;
 const G=Array.from({length:stop-start},(_,k)=>(P[start+k+1]-P[start+k])/2);
 const A=G.slice();A[i-start]+=d;A[j-start]-=d;
 if(A.some((x,k)=>band(x)!==band(G[k])))throw Error("band");
 const marks=[],clauses=new Set();
 for(let k=i+1;k<=j;k++){
  const q=P[k]+2*d,f=fac(q);marks.push([q,f]);
  for(const p of f)if(p!==q)clauses.add(p);
 }
 for(let t=0;t<D;t++)for(let k=0;k<A.length-t-1;k++)A[k]=Math.abs(A[k]-A[k+1]);
 const hot=A.slice(0,A.length-D).flatMap((x,k)=>x>1?[[start+k,x]]:[]);
 return [hot,[...clauses].sort((a,b)=>a-b),marks];
}
const A=witness(5417988,5417990,2), B=witness(5417992,5417995,-2);
if(String(A[1])!=="3,1709,6091,1156613"||String(B[1])!=="3,163,359,1601,31228573"||
 String(A[0])!=="5417974,3,5417976,3,5417980,2,5417982,4,5417984,4"||
 String(B[0])!=="5417980,2,5417982,2,5417984,2")throw Error([A,B]);
```
