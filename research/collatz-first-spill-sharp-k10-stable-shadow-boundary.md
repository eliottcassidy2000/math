# The stable-shadow spill boundary is exactly k=10

The [all-length shadow argument](https://github.com/eliottcassidy2000/math/blob/77dad32d691e66a818e6d7525495814d71ea5269/research/collatz-first-spill-stable-ternary-shadow-all-length-exclusion.md) gives a uniform harmonic debt bound below 14 for every distinct inverse branch from 2 on the minus rail. The finite [85-step census](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md) finds genuinely deeper routes, so it matters whether a rival stays in the shadow. One exact, bounded check of terminal heights closes the sharp shadow question.

**Theorem.** For \(n=8^k m-5\) with \(m\equiv1\bmod8\), \(m>0\), at the first spill \(y=(9^k m-5)/2\), a fresh smaller rival within the stable ternary shadow exists exactly for \(1≤k≤9\). “Within the shadow” means the inverse word uses at most \(2k+v_3(m)\) odd moves; there is no restriction on the number of even moves. At k≤9 the immediate odd predecessor gives the rival. At k≥10 all rivals must use more odd moves than that bound.

## Certifying the global coefficient floor with a finite endpoint check

Let a genuine inverse path of the \(3x-1\) shortcut start at 2, have j moves with s odd moves, and end at X. Its affine coefficient \(c=2^j/3^s\) satisfies
\[
 X=2c\,\prod_{\text{odd steps from }x}\left(1+\frac1{2x}\right),\qquad c\ge X/(2e^{14}),
\]
by the previous debt bound. Therefore any counterexample to \(c≥1\) ends below \(2e^{14}<2^{22}\). The deterministic forward orbit of each endpoint in that finite range either reaches 2 (and hence supplies its unique inverse route) or reaches a cycle not containing 2. Memoize exact decisions; there is no open-ended assumption in the calculation, and the included code checks integer safety and detects cycles. The check finds the following:

- 4,194,304 endpoint heights tested, of which **1,375,170** reach 2 (counting 2 itself).
- The longest path to 2 uses 330 shortcuts. No such path has \(3^s>2^j\).
- The only cycles found aside from the fixed 1 have lengths three and eleven, with representatives 5 and 17. The largest height encountered in the check is 3,293,075,932,912; all arithmetic used is exact.

It follows, for **every length and endpoint height**, that a genuine inverse route from 2 on the minus rail has \(c≥1\).

## Apply the floor at the first spill

The fresh shadow starts at \(-5/2\) and first goes to \(-2\). Thus its total affine coefficient a is at least \(2/3\), and the final magnitude X still has \(X/a≤3e^{14}\). For the true marked y the endpoint is \(a(9^k m/2)-X\). Once k≥10 the parenthesis is positive, and this is at least \(9^k m/3-2e^{14}>8^k m-5\). To check the numerical margin without floating point, use \(2e^{14}<2^{22}\) and \(9^{10}-3\cdot8^{10}=265558929>3\cdot2^{22}\); the normalized gap only increases thereafter.

For k≤9 the first odd inverse gives \(3^{2k-1}m-2\), smaller than n since \(8^k-3^{2k-1}>3\) on those nine rungs. It is in the shadow. The theorem gives no bound on what happens after a route has read a new ternary digit beyond \(2k+v_3(m)\).

## Exact endpoint replay

```js
function check(U){
const state=new Uint8Array(U+1), len=new Uint16Array(U+1), odd=new Uint16Array(U+1), big=new Map();
state[1]=1;state[2]=2;
const guard=Array.from({length:2001},(_,j)=>{let s=0;while(3n**BigInt(s)<=(1n<<BigInt(j)))s++;return s;});
let stats={U,targets:1,maxTime:0,maxValue:2,cycles:[],bad:[]};
function get(x){return x<=U?state[x]?(state[x]===1?[1,0,0]:[2,len[x],odd[x]]):null:big.get(x)??null}
function put(x,t,j,s){if(j>=guard.length)throw Error("raise prefix bound");if(x<=U){state[x]=t;len[x]=j;odd[x]=s;}else big.set(x,[t,j,s]);}
for(let n=3;n<=U;n++){
 if(state[n])continue;
 let x=n,path=[],seen=new Map(),entry;
 while(!(entry=get(x))){
   if(seen.has(x)){stats.cycles.push(path.slice(seen.get(x)));entry=[1,0,0];break;}
   seen.set(x,path.length);path.push(x);
   stats.maxValue=Math.max(stats.maxValue,x);
   if(!Number.isSafeInteger(3*x-1))throw Error("unsafe integer");
   x=x%2?(3*x-1)/2:x/2;
 }
 let [t,j,s]=entry;
 for(let m=path.length-1;m>=0;m--){
   const x=path[m];
   if(t===2){j++;s+=x%2;if(j>=guard.length||s>=guard[j])stats.bad.push([x,j,s]);stats.maxTime=Math.max(j,stats.maxTime);}
   put(x,t,j,s);
 }
}
 stats.targets=state.reduce((v,c)=>v+Number(c===2),0);
 return stats;
}
const out=check(2**22);
if(out.targets!==1375170||out.maxTime!==330||out.maxValue!==3293075932912||
   out.bad.length||JSON.stringify(out.cycles.map(x=>x.length))!=="[3,11]")throw Error("endpoint census");

```
