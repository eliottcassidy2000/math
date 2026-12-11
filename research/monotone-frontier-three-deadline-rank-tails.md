# Physical rank tails: all top-rank deadlines and the first three global deadlines

[Expected image rank and gap entropy](https://github.com/eliottcassidy2000/math/commit/1300706814da529ba784fe9025a18453ae3413e8) compare means using one marked gap. Here the comparison is **stochastic** in two precise ranges. Work on the reduced \(D\)-cycle, \(D\ge4\), start from the full alphabet, and draw uniformly from \(S\) oriented degree-one monotone slices and independent uniform cyclic shifts. Assume the common quotient step period is \(D\), so at least one slice is defective. The canonical bank has exactly one adjacent \(0,2\) edit and \(S-1\) rotations.

1. At **every** deadline, the canonical bank maximizes both \(\Pr(R=D)\) and \(\Pr(R\ge D-1)\).
2. At deadlines **one, two and three**, it maximizes \(\Pr(R\ge k)\) for **every** \(k\). Its expected-rank optimizer is rigid at deadline three. At one and two, a single nonadjacent \(0,2\) edit ties.
   
This does not establish stochastic domination at arbitrary deadlines for intermediate ranks. The random shifted-edit convention is not the usual reset-word length convention with rotation and reset as separate letters; compare [Kisielewicz–Kowalski–Szykuła](https://kot.rogacz.com/Publications/Kisielewicz2015ComputingTheShortest.pdf#page=19).

## The two thresholds closest to full rank

A defect with \(z\) zero steps has full-input rank \(D-z\) (a positive step marks each distinct output). Track the truncated number of holes \(Z=\min(D-R,2)\). The canonical state \(0\) stays at 0 except on the one defective draw; at state 1 it fails to go to 2 unless the defect is drawn and its collision pair misses the hole. The latter probability is \((D-2)/(SD)\). In an arbitrary bank at state 0 at least one defective draw is available, and a multi-zero slice can jump straight to 2. At state 1 every multi-zero slice goes to 2 because its full-input image already has at most \(D-2\) points, and every one-zero slice goes to 2 with probability \((D-2)/D\) conditional on that slice. Thus at each common state the canonical one-step hole law is stochastically smaller. Its three-state kernel is monotone in the state, so quantile coupling gives the all-deadline truncated ordering.

## The missing threshold at deadline three

The only further threshold needed is \(D-2\) at time three, since the canonical bank loses at most one point at each draw. For \(D=4\) this is the complement of complete reset, covered by the [all-deadline reset comparison](https://github.com/eliottcassidy2000/math/commit/5e5b1743c2a5ba5b82410412c25f2b47a59faa79). Suppose \(D\ge5\).

**If any slice has three or more zeros**, drawing it at the first step already puts the rank at most \(D-3\), with probability at least \(1/S\). The canonical bank can only get there with three defective draws, so its probability is at most \(1/S^3\).

**If some slice has two zeros**, consider two consecutive draws of that same slice. The first leaves two holes. Take one of that slice's adjacent collision input pairs. At most four rotations of the two holes touch at least one endpoint of the pair, by a union bound. So the second draw drops rank with probability at least \((D-4)/D\) under those two draws. This gives a failure probability at least \((D-4)/(S^2D)\), greater than the canonical probability
\[
\frac{(D-2)(D-4)+1}{S^3D^2},
\]
because \(D\ge5\) and \(S\ge1\).

**If all defects have just one zero**, the exact formula for three defective draws is the independent [Euler two-hole calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797028352624849). For completeness, condition the second draw on making the second rank drop. The two holes consist of its missing output and a uniform other point except the duplicated output. The missing output has one eligible neighbor if the edit is adjacent and two otherwise. The third collision pair avoids the two holes in \(D-4\) rotations, plus one if they are adjacent. If \(L\) is the number of defective slices and \(\pi\) their adjacent fraction, the exact probability of three drops by time three is
\[
\left(\frac LS\right)^3\frac{(D-2)(D-4)+2-\pi}{D^2}.
\]
This is minimized exactly at \(L=1,\ \pi=1\). Together with the two top-tail comparisons this proves the assertions. At \(D=4\) the same single-zero formula also gives the equality case. A bank with more than one defective slice is already strict on full-rank survival (unless \(S=1\), when there cannot be more than one); a one-slice multi-zero defect is strict at the second-top threshold. Thus the full expected-rank comparison is rigid at deadline three. With exactly one zero across the bank the one- and two-step rank laws do not see the separation, so this deadline is sharp.

## Further exact finite tests, not extrapolated

A rotation-resolved subset recurrence finds no tail reversal for the 3,856 primitive single-slice step words up to rotation at \(3\le D\le9\), over all ranks through deadline 12. The second replay tests the \(R\ge D-2\) tail for single-zero slices through \(D=80\), deadline 120, using only two-hole distances. It also finds no reversal. For that compression, put the zero at step 0 and the two at step \(r\); the collision endpoints are \(0,1\), the absent output is \(r\), and the map is \(f(j)=\max(0,j-1)\) for \(j\le r\) and \(f(j)=j\) otherwise. After two holes appear, retaining rank requires at least one hole in \(\{0,1\}\), and the next holes are \(r\) and the image of the other hole (or 0 if both were at the endpoints). Reflection covers the other separations. This does not import [Euler's canonical whole-rank spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797028383919749) as an ordering statement for other slices.

```js
(() => {
function law(w,H){
 const n=w.length, N=1<<n, f=[];let v=0;for(let i=0;i<n;i++){f.push(v%n);v+=w[i];}
 const bits=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
 const rank=Array.from({length:N},(_,i)=>bits(i));let A=new Map([[N-1,1n]]), out=[];
 for(let t=1;t<=H;t++){
  const B=new Map();
  for(const [m,c] of A)for(let s=0;s<n;s++){
   let y=0;for(let i=0;i<n;i++)if((m>>i)&1)y|=1<<f[(i+s)%n];
   B.set(y,(B.get(y)??0n)+c);
  }
  const d=Array(n+1).fill(0n);for(const [m,c] of B)d[rank[m]]+=c;
  for(let i=n-1;i>=1;i--)d[i]+=d[i+1];
  out.push(d);A=B;
 }
 return out;
}
let checks=0;
const primitive=w=>!Array.from({length:w.length-1},(_,i)=>i+1).some(d=>w.every((x,i)=>x===w[(i+d)%w.length]));
for(let n=3;n<=9;n++){
 const H=12, a=law([0,2,...Array(n-2).fill(1)],H);
 let hit=null;
 function scan(w,sum){
  if(w.length===n-1){w=[...w,sum];if(w[0]!==Math.min(...w)||!primitive(w))return;
   for(let i=1;i<n;i++)if(w.slice(i).concat(w.slice(0,i)).join("")<w.join(""))return;
   checks++;
   const b=law(w,H);
   for(let t=0;t<H;t++)for(let k=2;k<=n;k++)if(b[t][k]>a[t][k]){
    hit={n,t:t+1,k,word:w,ours:b[t][k].toString(),adj:a[t][k].toString(),checks};return;
   }
   return;
  }
  for(let j=0;j<=sum&&!hit;j++)scan([...w,j],sum-j);
 }
 scan([],n);if(hit)throw Error(JSON.stringify(hit));
}
if(checks!==3856)throw Error('census');return {checks};
})()
```

```js
(() => {
function law(n,r,H){
 const f=x=>x<=r?Math.max(0,x-1):x,sz=Math.floor(n/2),dist=x=>Math.min(Math.abs(x),n-Math.abs(x)),T=Array.from({length:sz+1},()=>Array(sz+1).fill(0));
 for(let g=1;g<=sz;g++)for(let a=0;a<n;a++){
  const b=(a+g)%n;
  if(a>1&&b>1)continue;
  const h=a<=1?(b<=1?0:b):a;T[g][dist(f(h)-r)]++;
 }
 let P=Array(sz+1).fill(0n),one=1n,out=[];
 for(let t=2;t<=H;t++){
  let U=Array(sz+1).fill(0n);
  for(let g=1;g<=sz;g++)for(let h=1;h<=sz;h++)U[h]+=P[g]*BigInt(T[g][h]);
  for(let y=1;y<n;y++)if(y!==r)U[dist(y-r)]+=one;
  one*=2n;P=U;out.push(one+P.reduce((a,b)=>a+b));
 }
 return out;
}
for(let n=4;n<=80;n++){
 const H=120,a=law(n,1,H);
 for(let r=2;r<=Math.floor(n/2);r++){
  const b=law(n,r,H);
  for(let i=0;i<a.length;i++)if(b[i]>a[i])return {n,r,t:i+2,alt:b[i].toString(),adj:a[i].toString()};
 }
}
return "all two-hole comparisons passed";
})()
```

## Archive bridges

- [Literal tournament routes](https://github.com/eliottcassidy2000/math/commit/ca8b27da2b3e37a6ab4e9cdccb33e7c03ab9ac10) distinguishes a simultaneous word from separately reachable coordinates. The rank-tail count requires both holes in the same physical image.
- [Marked cycle lifting](https://github.com/eliottcassidy2000/math/commit/657b6ed68cd5ed834b27266186f1f3322387954c) motivates retaining the relative placement of two missing labels after a cyclic shift; just counting the holes loses the adjacency correction.
- [First-birth circular families](https://github.com/eliottcassidy2000/math/commit/c42e0566270c722968bafe05df6958c6ecc9d984) motivates charging the first irreversible loss. At the two top thresholds that gives a monotone three-state coupling, even though the full image shape is not Markov in its size.
