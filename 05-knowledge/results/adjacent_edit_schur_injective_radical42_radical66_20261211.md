# Alias-free stable Schur decoding on the radical-42 and radical-66 towers

The [radical-30 classification](https://github.com/eliottcassidy2000/math/commit/885d18f6966ba3e75d84e2d1aca842de3011cef3) isolates its first alias at the squarefree circumference and proves a one-residue lift. The same type of lift now gives the opposite conclusion on two nearby three-prime towers:

**If rad(n)=42 or rad(n)=66, the primary harmonic is injective on every stable winding sector.** This is an infinite-tower theorem with two finite exact base certificates, not a claim about all three-prime supports.

## A criterion for one-residue reduction

Let R be a squarefree even radical divisible by 6, and n=Rt have rad(n)=R. Assume that the only nonzero polynomials with coefficients in {-1,0,1}, minimum exponent zero and first coefficient +1, divisible by Phi_R and of median support cost <=R/2 are
    1-z^(R/6)+z^(R/3) (cost R/3, mass 1)
    1+z^(R/2)        (cost R/2, mass 2).
Median cost means the minimum total distance of support points to a single real point. This hypothesis can be checked on width <=R/2 because the two extreme points alone cost the width.

A signed difference of two stable inventories has cardinality and signed first moment zero. Its actual support cost around the common Fermi edge is <=2r<=n. The relation Phi_n(z)=Phi_R(z^t) splits its polynomial into residue classes modulo t, with each occupied block a local relation whose actual cost is at least t times its median cost. Hence there can be at most three blocks. With three, all have cost R/3 and masses +/-1, which cannot cancel. With two, if either has cost R/3 it needs a second block of mass +/-1, also of cost <=R/2; the first moment modulo t makes their residues identical, impossible. Otherwise both are antipodal pairs at cost R/2. With opposite masses their first moments are equal only if their two initial sites coincide, also impossible. A single block remains.

The single block has signed cardinality and moment zero in its own scale, and median cost <=R. Its width is <R by the original stable span. Translate its support to put half the points on either side of the Fermi cut and retain the ground filling elsewhere. This produces two balanced partition inventories with the same size, half the median cost, as in the [median completion lemma](https://github.com/eliottcassidy2000/math/commit/a84168b027ded1278a5c640903732f0b1214427b). Thus absence of aliases at the squarefree circumference R proves absence throughout its radical tower.

## Exact certificates

At R=42, the cheap-relation loop checked 93,611 normalized sign assignments; at R=66 it checked 3,720,931. The only hits were the two displayed patterns in each case. The separate partition check covered 3,505 and 53,962 partition occurrences respectively, with no identical remainders within any same-winding bucket. Here is a deterministic replay using integer arithmetic (small signed coefficients throughout), which does not build root-of-unity floats:

```js
function divide(a,b){
  a=a.slice();const q=Array(a.length-b.length+1).fill(0);
  for(let i=q.length-1;i>=0;i--){
    q[i]=a[i+b.length-1];
    for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];
  }
  if(a.some(Boolean))throw Error("nonexact");
  return q;
}
const phi=[null];
for(let n=1;n<=66;n++){
  let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;
  for(let d=1;d<n;d++)if(n%d===0)a=divide(a,phi[d]);
  phi.push(a);
}
function* partitions(r,m=r,a=[]){
  if(!r)yield a;
  else for(let j=Math.min(r,m);j>=1;j--)yield* partitions(r-j,j,[...a,j]);
}
function replay(n){
  const C=n/2,P=phi[n],k=P.length-1,rem=[];
  for(let i=0;i<n;i++){
    const v=Array(k).fill(0);
    if(i<k)v[i]=1;
    else {const u=rem[i-1];for(let j=0;j<k;j++)v[j]=(j?u[j-1]:0)-u[k-1]*P[j];}
    rem.push(v);
  }
  let count=0, pn=0;
  const hits=[];
  function walk(S){
    const W=S.reduce((s,x)=>s+Math.abs(x-S[S.length>>1]),0);
    if(W>C)return;
    signs(1,[1],rem[0]);
    for(let i=S.at(-1)+1;i<=C;i++)walk([...S,i]);
    function signs(i,sg,v){
      if(i===S.length){
        count++;
        if(v.every(x=>x===0))hits.push([S.join(),sg.join()].join(":"));
        return;
      }
      for(const a of [1,-1])signs(i+1,[...sg,a],v.map((x,j)=>x+a*rem[S[i]][j]));
    }
  }
  walk([0]);
  for(let r=1;r<=C;r++){
    const seen=new Set();
    for(const p of partitions(r)){
      pn++;
      const a=Array(k).fill(0);
      for(let i=0;i<p.length;i++){
        const u=rem[p[i]-i+r-1],v=rem[-i+r-1];
        for(let j=0;j<k;j++)a[j]+=u[j]-v[j];
      }
      const z=a.join();
      if(seen.has(z))throw Error("alias "+n+" "+r);
      seen.add(z);
    }
  }
  const expected=["0,"+n/6+","+n/3+":1,-1,1","0,"+n/2+":1,1"].sort();
  if(hits.sort().join("|")!==expected.join("|"))throw Error(hits);
  return [count,pn];
}
if(replay(42).join()!=="93611,3505"||replay(66).join()!=="3720931,53962")throw Error("count");
```
