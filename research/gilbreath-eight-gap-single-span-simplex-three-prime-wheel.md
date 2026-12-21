# One endpoint span and a three-prime wheel certify eight Gilbreath appends

Euler's [individual-gap boxes](https://github.com/eliottcassidy2000/math/blob/486a3f4d1f48b275e23cf021c586c1348241e458/research/euler-gilbreath-eight-gap-actual-prime-scale-boxes.md) can be replaced by a single global height constraint. This uses the [shared-phase tropical compiler](https://github.com/eliottcassidy2000/math/blob/dd7e4b0518a2842ce36bbd26e4467ef953cc008a/research/gilbreath-eight-appends-234-width638-shared-phase-tropical-compiler.md).

Start the odd-prime list at 3, write its nth prefix endpoint p_n (p_0=3), and let S_n=(p_(n+8)-p_n)/2. The hypothetical eight *positive* half-gaps x satisfy sum x_i≤S_n. No individual next-gap magnitude is supplied.

**Exact results on the million-half-gap panel.**

- For every prefix n=45..1,048,568, all such positive eight-gap vectors are safe. The start at n=45, prime 211, is sharp: at n=44 (prime 199), S=26 and x=(1,1,1,1,19,1,1,1) gives bottom values (1,1,1,1,2,1,1,0). Its total is the exact endpoint span to prime 251, not an artificial increase of the budget.
- Add just the congruence tests at 3,5,7 for hypothetical intermediate endpoints (allowing the small prime itself). Then **every prefix n=0..1,048,568** is safe. For n=0..44 there are only 1,521 eight-gap vectors passing these tests with total at most the stated span, and literal replay certifies all. Neither {3,5}, {3,7}, nor {5,7} suffices for the whole early panel: their respective numbers of failing prefixes are 3, 12, 19. The three-prime wheel is thus inclusion-minimal among its subwheels.
- The full-panel span compiler requires at most **863** old entries. The longest block certificate is at n=648518, prime 9,739,339, actual span 182. This is a finite width witness, not an obstruction to a different compiler.

## Why a simplex is the correct object

Fix the named incoming parity phase e in F2^8. The initial positive minima are a_i=1 for odd lanes and 2 for even lanes. Every compatible integral lift has x=a+2u with nonnegative u and sum u≤floor((S−sum a)/2). Thus the phase cells are literal shifted lattice simplices, with their exact binomial/Ferrers counts. For any lower-corner l in one such phase cell, the residual budget gives the sharp coordinate hull
```
h_i ≤ l_i + 2 floor((S−sum l)/2).
```
Intersect with the current branch bounds. Apply the same parity interval gluing through the exact old edge (no new phase choices). If all bottom upper bounds are ≤1 we certify the whole cell. Otherwise divide one interval at its parity midpoint, intersect both children with the same simplex, and repeat. At a singleton the old-edge recurrence is exact. The proof tree never silently discards a feasible lift or invents an independent cap per overlap.

The plain global phase hull certifies every early prefix after n=73. Exactly 15 residual prefixes between 45 and 73 are resolved using simplex branching; for example n=73 needs just 15 branch visits and n=59 needs 8609. (The plain hull is deliberately weaker than an independent exact composition replay.) All these computations use only the endpoint span and the old edge.

The later block compiler starts with the uniform entering-coordinate cap S−7, since the other seven positive gaps cost at least seven. The **cap at the binary onset is G=max(S−7,H_old)**, where H_old is the maximum of the actual old edge: the initial nonbinary sweeps can import old heights. This correction (also emphasized by Shannon) raises the cap on 5,324 tested prefixes. The rerun leaves the exact same frontier and maximum width. The block compiler accepts when min d_i≥G−1. It certifies every prefix after n=217, so the early exact simplex certificates and the later block certificates overlap. The maximal endpoint span anywhere in this panel is 195, bigger than the old common cap 81: the proof is not merely rerouting the original cap-81 theorem.

The wheel repair is a genuinely coarser prime-side certificate. We enumerate only increasing marked endpoints in the bounded span which avoid the three small prime divisors, with no appeal to primality of the other interior positions. A sum bound, a parity simplex, and a modular exclusion wheel act on the same integral tuple. This is the simplex-number/Young-diagram analogue of gluing a marked lattice lift across realizations.

## Reproduction of the early theorem and the sharp counterexample

```js
function phaseRun(w,l,h){let a=l.slice(),z=h.slice(),k=a.length;
 for(let b of w){let l=b,h=b;for(let j=0;j<k;j++){let x=a[j],y=z[j],q=(x^l)&1,m=Math.max(0,x-h,l-y);a[j]=m+((m^q)&1);z[j]=Math.max(y-l,h-x);l=x;h=y}}
 let max=0;for(let i=0;i<k;i++){max=Math.max(max,z[0]);for(let j=0;j<k-i-1;j++){let q=(a[j]^a[j+1])&1,m=Math.max(0,a[j]-z[j+1],a[j+1]-z[j]);z[j]=Math.max(z[j]-a[j+1],z[j+1]-a[j]);a[j]=m+((m^q)&1)}}return max}

function solve(w,S,ph,limit=1e6){let lo=Array.from({length:8},(_,j)=>ph>>j&1?1:2),hi=lo.map(x=>x+2*Math.floor((S-lo.reduce((s,x)=>s+x,0))/2)),Q=[[lo,hi]],nodes=0;
while(Q.length){let [l,h]=Q.pop();if(++nodes>limit)return {st:"limit",nodes};let sum=l.reduce((s,x)=>s+x,0);if(sum>S)continue;h=h.map((x,j)=>Math.min(x,l[j]+2*Math.floor((S-sum)/2)));if(phaseRun(w,l,h)<=1)continue;let widths=h.map((x,j)=>x-l[j]),max=Math.max(...widths),j=widths.lastIndexOf(max);if(!max)return {st:"bad",nodes,x:l};let mid=l[j]+2*Math.floor((h[j]-l[j])/4),h0=h.slice(),l1=l.slice();h0[j]=mid;l1[j]=mid+2;Q.push([l,h0],[l1,h])}
return {st:"safe",nodes}}

const s=new Uint8Array(2000),P=[];
for(let i=2;i*i<s.length;i++)if(!s[i])for(let j=i*i;j<s.length;j+=i)s[j]=1;
for(let i=3;i<s.length;i+=2)if(!s[i])P.push(i);
let E=[],rows=[],hard=0;
for(let n=0;n<=217;n++){
 if(n){let x=(P[n]-P[n-1])/2,v=[x];for(let y of E){x=Math.abs(x-y);v.push(x)}E=v;}
 let S=(P[n+8]-P[n])/2,p=P[n];if(n<=44)rows.push({n,p,S,E});
 if(n>=45)for(let ph=0;ph<256;ph++){
  let l=Array.from({length:8},(_,j)=>ph>>j&1?1:2),B=l.reduce((s,x)=>s+x,0);if(B>S)continue;
  let h=l.map(x=>x+2*Math.floor((S-B)/2));
  if(phaseRun(E,l,h)>1){let r=solve(E,S,ph,1000000);if(r.st!=="safe")throw Error("simplex "+n+" "+ph);hard++;}
 }
}
let v=rows[44].E,bottom=[];for(let x of [1,1,1,1,19,1,1,1]){let u=[x];for(let y of v){x=Math.abs(x-y);u.push(x)}v=u;bottom.push(v.at(-1))}
if(rows[44].p!==199||rows[44].S!==26||bottom.join()!=="1,1,1,1,2,1,1,0")throw Error("sharp");
function wheel(row,qs){
 let {p,S,E}=row,A=[];for(let x=1;x<=S;x++){let z=p+2*x;if(qs.every(q=>z===q||z%q))A.push(x)}
 let count=0;
 function rec(d,k,j,last,bad){if(k===8){count++;return !bad;}
  for(let i=j;i<=A.length-(8-k);i++){let x=A[i]-last,v=[x];for(let y of d){x=Math.abs(x-y);v.push(x)}
   if(!rec(v,k+1,i+1,A[i],bad||v.at(-1)>1))return false;}return true;
 }
 return {ok:rec(E,0,0,0,false),count};
}
let counts=[];for(let qs of [[3,5],[3,7],[5,7],[3,5,7]]){
 let fail=0,count=0;for(let row of rows){let r=wheel(row,qs);fail+=!r.ok;count+=r.count;}counts.push([fail,count]);}
if(counts.map(x=>x[0]).join()!=="3,12,19,0"||counts[3][1]!==1521)throw Error("wheel");
console.log({hard,counts,bottom});
```

For the million-prefix block replay use the block tables and sweep code in the pinned shared-phase compiler, with the following changes: set W=2048, scan n=1..Q−8, remove the early common-cap phase test, and track H_old as the maximum x written into E during each old-edge update (its unobserved binary remainder is ≤1), and replace the min≥G−1 test with min≥max(H_old,(p[n+8]−p[n])/2−7)−1. (Keep the actual old-edge cap and binary-onset tests unchanged.) The resulting last block failure is 217, maximum width 863 at prefix 648518. The early proof above supplies the overlapping initial interval. No infinite prime-span estimate is inferred from the finite panel.
