# Three-position seam repairs close ALL lane counts also in radices 6, 7, 8

Extends the convex repair theorem in radices 9–20 (c69c94b185352d603eb4c4eeefd8ba4beb157ba5 and independent Euler 4a9844b0946c4eebabf3bffa25792d9fe2269e82). The small missing two-position cases are not obstructions to the method: a single neighboring digit suffices, but the side matters. Every radix b=6,...,20 now has the full all-r first-excess location theorem.

## The side-selective gluing

The five-state carry set [-2,2] is invariant even for digit labels in [-1,2b], since (k+c-d)/b lies strictly between -3 and 3 whenever k∈[0,2b−1]. Primary-output uniqueness still holds because b>5. For all indices extend antiperiodically: c_(i+r)=-c_i, k_(i+r)=m-k_i, d_(i+r)=m-d_i. This lets us move the signed seam to any index by rotating and complementing wrapped positions. It is a weight-preserving affine bijection on fibers since b^r=-1 mod b^r+1. The labels in the extension belong to [-1,2b]. In particular after choosing any originally forbidden pair we can extend to either side, without changing its two digit labels. For r>=3 any three consecutive positions occupy distinct sites and thus can be treated as a literal local block with unchanged exterior.

For the remaining two-position D values in b=6,7,8, define
  f3(s)=sum_(u+bv+b²w=s) binom(m,u)binom(m,v)binom(m,w),
  P_E(c,e)=f3(E+b³e-c).
The same entrywise convex dominance criterion applies; the intermediate carries exist by successive reduction mod b and stay in range. The set of residual pair sums from the previous exact certificate is
- b=6: [9,32,45,68],
- b=7: [3,10,45,52,59,94,101],
- b=8: [3,4,11,60,67,68,75,124,131,132].
For b=6 and 8 append the next digit: E=D+b²d. For b=7 PREPEND the previous digit: E=d+bD. In all cases permit every d∈[-1,2b], independent of exterior. There are 30, 112, and 78 distinct E respectively. Every one has an exact convex pair repair with weight denominator W=64b² and gain 1+1/W. Candidate X,Y are all sums of three primary digits shifted by an allowed endpoint carry difference.

The proof is the same exterior pairing as before: for each exterior context, a local replacement preserves the endpoints and changes only the target by the corresponding weighted sum; the wrap count and outside carries for the new full word are uniquely determined. Taking the convex mixture strictly improves a nonzero fiber. For b=7, appending instead of prepending leaves 18 failures in this particular arithmetic certificate. This is a genuine asymmetric choice of which side to retain, not a new assumption on target words.

## Exact replay

```js
const missing={6:[9,32,45,68],7:[3,10,45,52,59,94,101],8:[3,4,11,60,67,68,75,124,131,132]};
function run(b,ds){
 let m=2*b-1,bb=b*b,B=b**3,bin=[1n];
 for(let i=1;i<=m;i++)bin.push(bin[i-1]*BigInt(m-i+1)/BigInt(i));
 let f=Array(m*(1+b+bb)+1).fill(0n);
 for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)for(let k=0;k<=m;k++)f[i+b*j+bb*k]+=bin[i]*bin[j]*bin[k];
 const P=D=>Array.from({length:25},(_,i)=>f[D+B*(Math.floor(i/5)-2)-(i%5-2)]||0n);
 const cs=new Set;
 for(let i of [b-1,b])for(let j of [b-1,b])for(let k of [b-1,b])for(let c=-2;c<=2;c++)for(let e=-2;e<=2;e++)cs.add(i+b*j+bb*k-B*e+c);
 const v=[...cs].sort((a,b)=>a-b).map(d=>[d,P(d)]),W=BigInt(64*bb),Dset=new Set;
 for(let D of ds)for(let d=-1;d<=2*b;d++)Dset.add(b===7?d+b*D:D+bb*d);
 for(let D of Dset){
  let A=P(D),best=null;
  for(let i=0;i<v.length&&!best;i++)for(let j=i;j<v.length&&!best;j++){
   let lo=0n,hi=W;
   for(let k=0;k<25;k++){
    let p=v[i][1][k]-v[j][1][k],q=A[k]*(W+1n)-W*v[j][1][k];
    if(p>0n){if(q>0n){let l=(q+p-1n)/p;if(l>lo)lo=l}}
    else if(p<0n){if(q>0n){lo=W+1n;break}let h=(-q)/(-p);if(h<hi)hi=h}
    else if(q>0n){lo=W+1n;break}
   }
   if(lo<=hi)best=[v[i][0],v[j][0],lo];
  }
  if(!best)throw Error("missing "+b+" "+D);
  let [x,y,w]=best,p=P(x),q=P(y);
  if(A.some((z,k)=>w*p[k]+(W-w)*q[k]<(W+1n)*z))throw Error("replay");
 }
 // r=2, where we cannot add a third physical position:
 let F=Array(bb+1).fill(0n);
 for(let a=0;a<=m;a++)for(let c=0;c<=m;c++)F[(a+b*c)%(bb+1)]+=bin[a]*bin[c];
 let max=F.reduce((a,c)=>a>c?a:c),win=F.map((x,i)=>x===max?i:-1).filter(x=>x>=0);
 let exp=[...new Set([b-1,b].flatMap(a=>[b-1,b].map(c=>(a+b*c)%(bb+1))))].sort((a,c)=>a-c);
 if(String(win)!==String(exp))throw Error("two-lane");
 return [b,Dset.size,win];
}
for(let b=6;b<=8;b++)console.log(run(b,missing[b]));
```

Executed exact search and verified entries for all distinct E (including all possible extended-range third digits). The direct r=2 winner residues are [4,5,35,36], [5,6,48,49], [6,7,63,64]. Together with the all-order central parity theorem this covers all r>=2 in bases 6–20.

The reusable pattern is the asymmetric Ferrers extension of a failed two-column certificate, the signed-table seam preserving the actual carry register, and the three-vs-two reading budget of the named switch model: add only one neighboring position, and choose its shore by radix. The numerical threshold at b=9 is no longer a limitation on the theorem. This remains a statement about alternating repunit fiber maxima; digit frequency of pi and unrestricted radices remain separate.
