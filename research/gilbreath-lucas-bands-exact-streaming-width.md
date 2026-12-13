# Exact streaming width of a Lucas interval band

Read first the [one-length Lucas band](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8838f4708ae21315d), the [two-sided seam calculation](https://github.com/eliottcassidy2000/math/commit/2fadb155210ea19b95a322798dd16a367da429b2), and the [cap-three defect margin](https://github.com/eliottcassidy2000/math/commit/289b615270ae0f68b1feeaab53ae21044e2f806a). This is a one-pass, fixed-order state bound for an arbitrary mark word, not a query bound, not a count of only crossing terms, and not a prime-cone theorem.

Let the marks be read from index 0 to n−1. The apex high bit is the XOR of the all-one length-a products with starts in J={j:j is a submask of n−a}. At a cut c (after marks 0,...,c−1), let k be the number of selected intervals crossing the cut. Keep u, the number of those intervals whose left part is all ones, and b, the parity of all completed intervals on the left. This is a sufficient statistic. **Exactly the reachable pairs (u,b) are necessary**, not all 2(k+1) pairs in general.

Indeed the left-acceptable crossing intervals are a terminal segment of starts; the right-acceptable ones are an initial segment of starts. If the right accepts v, the crossing contribution is max(0,u+v−k) mod 2. Every v occurs (run lengths reach distinct right thresholds). Setting the right side all zero separates pairs with different b. For two different u with the same b, choose v so the larger u gives precisely one overlap and the smaller gives none. Conversely these two pieces determine the residual function on every suffix, including its internal intervals. Hence the reachable-pair count is the exact minimum width of a deterministic ordered branching program at that cut (equivalently, exact number of memory states there if the position is known).

## Count the reachable pairs without listing prefixes

Partition the possible trailing-one lengths L∈[0,c] into k+1 bins, with breaks at c−j for the crossing starts j (sorted increasingly as thresholds). A bin [l,r] gives one value u. Its two possible b values both occur exactly if at least one of these tests holds:
1. l≤c−a−1.
2. Some finished interval starts at j with l<c−j≤r.

To see this, a trailing run of length L, when not the entire prefix, has a preceding zero at c−L−1. The unrestricted segment before that zero has length c−L−1. It contains a whole selected interval iff that length is at least a, because 0 is selected. If it does, set this segment all zero or make just its first interval all ones to get both b values. If not, the only true finished intervals lie in the trailing run. Their parity changes exactly at their distinct thresholds c−j; the same description applies to the all-one prefix. Summing one state per bin and another for each bin passing either test gives the exact width.

For the 42-site band with starts 0,2,4,6, the middle cut c=21 has exactly **five** states, with no completed parity yet. The largest width is **six**, at c=37, even though only three intervals still cross there. Thus the cut with the most crossing intervals need not be the memory bottleneck. Conversely the general upper bound 2(k+1) can be attained: take all starts, n≥3a−1, and cut c=2a. All a−1 crossing thresholds are ≤a−1, so every bin passes the first test. As a literal Lucas example, n=17,a=6 has width ten at c=12.

## Constant work per incoming mark

For a≥2 there is at most one retiring start c−a+1 and at most one new start c. On reading zero, set u to zero and leave b unchanged. On reading one, the retiring interval contributes iff it exists and u=k: it is the earliest crossing interval, which qualifies only if all k left parts qualify. XOR its contribution into b, subtract the qualifying retired interval from u, and add one to u if the new start is selected. The crossing count k is schedule data, not word data. For a=1 simply XOR selected bits. This keeps only the exact residual state, without storing the length of the some possibly long suffix run. It is a reusable ordered-seam register; losing the completed parity bit would confuse prefixes with identical crossing thresholds.

## Replay

Exhaustive truth tables for all 728 cuts at widths one through twelve check the reachable width and direct apex evaluation.
```js
const starts=(n,a)=>Array.from({length:n-a+1},(_,j)=>j).filter(j=>(j&~(n-a))===0);
function width(n,a,c){
 const J=starts(n,a), K=J.filter(j=>j<c&&j+a>c).map(j=>c-j).sort((x,y)=>x-y);
 const B=J.filter(j=>j+a<=c).map(j=>c-j);
 const edge=[0,...K,c+1];let W=0;
 for(let u=0;u<=K.length;u++){
  const l=edge[u],r=edge[u+1]-1;
  W+=1+Number(l<=c-a-1||B.some(t=>t>l&&t<=r));
 }
 return W;
}
function bit(n,a,x){
 let u=0,b=0,k=0;const m=n-a,J=j=>j>=0&&j<=m&&(j&~m)===0;
 for(let c=0;c<n;c++){
  const y=x>>c&1;
  if(a===1){if(J(c))b^=y;continue;}
  const old=+J(c-a+1),fresh=+J(c),done=+(old&&u===k);
  if(y){b^=done;u+=fresh-done;}else u=0;
  k+=fresh-old;
 }
 return b;
}
let total=0;
for(let n=1;n<=12;n++)for(let a=1;a<=n;a++){
 const J=starts(n,a), mask=(1<<a)-1;
 const value=Array.from({length:1<<n},(_,x)=>J.reduce((p,j)=>p^+(((x>>j)&mask)===mask),0));
 if(value.some((b,x)=>bit(n,a,x)!==b))throw Error('automaton');
 for(let c=0;c<=n;c++){
  const F=new Set();
  for(let u=0;u<1<<c;u++){let row=0n;for(let v=0;v<1<<(n-c);v++)row|=BigInt(value[u|(v<<c)])<<BigInt(v);F.add(row);}
  if(F.size!==width(n,a,c))throw Error([n,a,c,F.size,width(n,a,c)]);total++;
 }
}
if(total!==728||width(42,36,21)!==5)throw Error([total,width(42,36,21)]);

const widths=Array.from({length:43},(_,c)=>width(42,36,c));
if(Math.max(...widths)!==6||widths[37]!==6||width(17,6,12)!==10)throw Error('examples');
console.log(total);
```
