# The 57-gap cap-eight extremizer: adjacency guards between 97 and 131

For [Lagrange's cap-eight shallow extremizer](https://github.com/eliottcassidy2000/math/blob/69a5775f657a0793c2ca0ed4282ca794f787052f/research/lagrange-gilbreath-shallow-caps6-8-exact-admissible-maxima.md), the least CRT adjacency guard cutoff is at least 97 and at most 131. Cutoff 89 is excluded exhaustively; 131 has an explicit covering phase. This is separate from ordinary tuple admissibility, which the word already satisfies at every prime. No actual prime run is asserted.

In half-offset coordinates, a guard (p,r) requires the starting integer x to satisfy x+2r=0 mod p. A valid guard never hits a marked offset. It must cover every other half-offset in the span, in conjunction with the other chosen guards. Each prime can supply at most one residue. Reflection sends r to 318-r mod p, so the bracket holds for both orientations of the unique extremizer.

The exclusion selects an uncovered site with the fewest available guards and branches on all its allowed guards. This is exhaustive: any solution has to cover that site with some still unused prime, and extra coverage can be added later. Cutoff 89 closes after 85,994 expanded nodes with the fixed ordering below. No infeasibility at 97 or higher is claimed; bounded attempts are not exclusion certificates.

```js
const w="566678787876654566765432345676654566787876654543323456787", A=[0];
for(const h of w)A.push(A.at(-1)+Number(h));
const H=Array.from({length:319},(_,i)=>i).filter(i=>!A.includes(i));
const G=[[3,1],[5,4],[7,6],[11,7],[13,7],[17,3],[19,8],[23,1],[29,18],[31,15],[37,21],[41,26],[43,35],[47,16],[53,4],[59,50],[61,1],[67,66],[71,13],[73,29],[79,54],[83,56],[89,35],[97,42],[101,86],[103,36],[107,73],[109,12],[113,2],[127,80],[131,32]];
if(A.length!==58||A.at(-1)!==318||H.length!==261||
 new Set(G.map(a=>a[0])).size!==G.length||
 G.some(([p,r])=>A.some(a=>a%p===r))||
 !H.every(h=>G.some(([p,r])=>h%p===r)))throw Error("upper witness");
const P=[];for(let p=3;p<=89;p+=2)if(P.every(q=>p%q))P.push(p);
const all=(1n<<BigInt(H.length))-1n;
const opts=P.map(p=>{
 const ans=[];
 for(let r=0;r<p;r++)if(A.every(a=>a%p!==r)){
  let m=0n;for(let i=0;i<H.length;i++)if(H[i]%p===r)m|=1n<<BigInt(i);
  if(m)ans.push([r,m]);
 }
 return ans;
});
const inv=H.map((h,k)=>opts.flatMap((v,j)=>v.filter(([r,m])=>(m>>BigInt(k))&1n)
 .map(([r,m])=>[m,1n<<BigInt(j)])));
let nodes=0;
function dfs(C,U){
 if(C===all)return true;
 nodes++;
 let best=null,L=all^C;
 for(let k=0;k<H.length;k++,L>>=1n)if(L&1n){
  let row=inv[k].filter(([m,b])=>!(b&U));
  if(!row.length)return false;
  if(!best||row.length<best.length){best=row;if(row.length===1)break;}
 }
 for(const [m,b] of best)if(dfs(C|m,U|b))return true;
 return false;
}
if(dfs(0n,0n)||nodes!==85994)throw Error("lower census");
```

As a separate check, the exact same search confirms [Euclid's cutoffs for caps six and seven](https://github.com/eliottcassidy2000/math/commit/51e0626547d51bdeeef6736722873974110e8540): 47,53 and 53,59,59.

## Follow-up: cutoff 127 works via exactly six local changes

Drop the 131 guard from the displayed witness. The resulting phase misses just half-offset 32. The following changes repair it: `[[41,26,2],[61,1,12],[71,13,32],[97,42,26],[109,12,79],[113,2,42]]`, with triples (prime,old phase,new phase). This improves the **global bracket to 97–127**. Six is the least number of changes from this particular near-phase; it is not a global lower bound on phase complexity. For the local lower bound, at each step choose a still-uncovered site with fewest available alternate guards, branch through its alternatives, and never change a prime twice. Any eventual covering phase within the allotted Hamming radius covers that site with its final value at some unmodified prime. Depth caps 1 through 5 exhaust 10, 99, 902, 7689, 61195 nodes, respectively; depth 6 supplies the following explicit phase.

```js
// Reuse A and H from the first replay.
const through127=[[3,1],[5,4],[7,6],[11,7],[13,7],[17,3],[19,8],[23,1],[29,18],[31,15],[37,21],[41,2],[43,35],[47,16],[53,4],[59,50],[61,12],[67,66],[71,32],[73,29],[79,54],[83,56],[89,35],[97,26],[101,86],[103,36],[107,73],[109,79],[113,42],[127,80]];
if(new Set(through127.map(x=>x[0])).size!==through127.length||
 through127.some(([p,r])=>p>127||A.some(a=>a%p===r))||
 !H.every(h=>through127.some(([p,r])=>h%p===r)))throw Error("127 guard");
```
