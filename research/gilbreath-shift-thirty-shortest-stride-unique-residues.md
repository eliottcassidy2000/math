# Both exact minimum strides give unique CRT classes

The [global product theorem](https://github.com/eliottcassidy2000/math/blob/8ae0bd46ca3417530a446f0bcf349d663f50f874/research/gilbreath-shift-thirty-joint-23-target-minimum-stride.md) determines the least modulus for clearing the 23 named extra sites of the two near misses. Here we fix each optimal product and check every endpoint-compatible residue assignment **without deleting dominated or duplicate target masks**. Both products admit exactly one assignment. At each, exactly 21 of the 23 sites are covered by a unique prime; only two have a backup. Therefore varying residues at the same stride cannot supply a second progression for the scan, and dropping any prime destroys the named cover.

This calculation is independent of how the minimal products were obtained. Their factorizations fix the prime lists. The branching proof is elementary: pick an uncovered target; any completion must choose one of its currently free, endpoint-compatible covering residues. Try all of them. The resulting canonical residue vectors are deduplicated. A completion before every prime has been chosen would contradict the already-proved nine-prime exact minimum; the replay also checks that this never occurs.

```js
const H=[32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300], E=[0,30,62,99,137,167,215,245,275,305,335,365];
const W=[[11,[[5,1],[11,9],[13,12],[17,8],[19,3],[29,10],[31,2],[71,69],[131,32]]],[12,[[11,9],[13,12],[17,10],[19,8],[23,2],[29,10],[47,3],[101,60],[131,32]]]];
for(const [n,expected] of W){
 const A=expected.map(([p])=>[p,Array.from({length:p},(_,r)=>r)
  .filter(r=>E.slice(0,n).every(e=>e%p!==r))
  .map(r=>[r,H.reduce((s,h,j)=>s|(h%p===r?1<<j:0),0)]).filter(x=>x[1])]);
 const ans=new Set();
 function go(S,used,B){
  if(!S){if(B.length!==9)throw Error("short support");ans.add(JSON.stringify(B.slice().sort((a,b)=>a[0]-b[0])));return;}
  let C=null;for(let j=0;j<23;j++)if(S>>j&1){
   const T=A.flatMap(([p,V],i)=>used>>i&1?[]:V.filter(([,m])=>m>>j&1).map(([r,m])=>[i,p,r,m]));
   if(!C||T.length<C.length)C=T;
  }
  for(const [i,p,r,m] of C)go(S&~m,used|(1<<i),[...B,[p,r]]);
 }
 go((1<<23)-1,0,[]);
 if(ans.size!==1||!ans.has(JSON.stringify(expected)))throw Error("CRT class count");
 if(H.filter(h=>expected.filter(([p,r])=>h%p===r).length===1).length!==21)throw Error("private target count");
}
```

These are exact rereads of the named target data, not lower bounds for arbitrary endpoint searches or an assertion of primality.
