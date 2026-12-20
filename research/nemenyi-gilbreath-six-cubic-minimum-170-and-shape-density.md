# The exact consecutive-prime span is 170 for a six-site cubic escape

The primes
```
330304769 330304847 330304879 330304889 330304901 330304939
```
are consecutive, their two fourth differences vanish, and every five-site deletion has ten positive distinct half-gap board entries. Trial division through the square root of each integer in the interval verifies consecutiveness. The six boards, in order of omitted point, are:
```
16 5 6 19 11 1 13 10 12 2
55 5 6 19 50 1 13 49 12 37
39 21 6 19 18 15 13 3 2 1
39 16 11 19 23 5 8 18 3 15
39 16 5 25 23 11 20 12 9 3
39 16 5 6 23 11 1 12 10 2
```
This realizes one of the four templates from the [exact wheel floor](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc988185f1ed35037520b6f58bfe401706327c0/abstract-concepts/polynomial-digit-carry-color-sign-safe-block.md) and improves the [span-180 witness](https://github.com/eliottcassidy2000/math/blob/c60900636fa2b596f4d953a18b3ae7cba2de51c3/research/nemenyi-gilbreath-six-cubic-consecutive-prime-witness.md). A passing window starting at 2, 3 or 5 is ruled out by checking the unique six-prime window from each start; all fail the fourth-difference test. For later starts an admissible wheel is necessary. Thus **170 is the exact minimum span**. An ascending segmented scan of 24 cubic span-170 windows with all primes below 335544323 found exactly this one passing, so it is also the earliest start at the minimum span.

## The shape count grows cubically

Let H be the physical span bound and T=H/10. Apart from an O(T²) exceptional set of exact hyperplanes, the balanced sign test and prime wheels suffice for *every* deletion board. There are
```
(101/1500) T³ + O(T²)
```
admissible passing gap shapes, counting orientation and any common dilation, not counting translations. Of these, the ones whose half-gaps have gcd 1 number
```
25/(403 ζ(3)) · T³ + O(T²).
```
These are shape counts, not counts of actual occurrences.

**Real chambers.** The stable interior of any possible six-site escape has first differences of half-gaps of signs −−++ or ++−−. In coordinates c,q,r, with q>r>0, its half-gaps are
```
(c+s(q+2r), c+sr, c, c+s(q−r), c+s(3q−2r)),  s=+1 or −1.
```
For s=+1 the region is c>0, c+q≤T, 0<r<q, of volume T³/6. For s=−1 set v=c−q, then 0<v≤T and max(0,q−v/2)<r<min(q,v/2). For fixed v the area is v²/4 (integrate q on [0,v/2], v−q on [v/2,v]), so the volume is T³/12. Signs with three consecutive equal signs give equal two entries in a consecutive five-site board. A zero at any gap difference is already excluded.

To check no *full open chamber* has a forced repeat for any deletion, expand each row using its proposed signs. In each deletion there are 64 choices. The numbers of strictly feasible chambers, in order of omitted index, are (2,2,13,13,2,2) for s=+1 and (2,5,2,2,5,2) for s=−1. In every one the ten linear coefficient vectors are distinct. Thus repeated or zero entries occur only on finitely many linear hyperplanes, each carrying O(T²) integer shapes. The exact replay below checks the chamber assertions. It uses a pointed three-dimensional cone: with the positive gap and q,r constraints, the closure lies in the pointed region c≥0, q≥r≥0. Its rays come from intersecting two independent bounding planes. Strict feasibility holds exactly when each inequality is positive on at least one feasible ray (sum the witnesses).

**Wheels and primitivity.** There are 9 passing triples mod 3 out of 27 and 101 mod 5 out of 125 for each orientation, by the short replay. Only those wheel primes need testing (physical gaps are even, and six marks cannot cover a prime ≥7). CRT multiplies the densities. For gcd 1, omit the zero residue triples at 3 and 5: the factors become 8/27 and 100/125. At every other prime the factor is 1−p⁻³, since gcd(c,q,r) is exactly the half-gap gcd. The primitive lattice count follows by Möbius inversion over divisors coprime to 15, with error O(T² Σ_d d⁻²). Multiplying by total volume T³/4 gives both constants.

```js
const add=(a,b)=>a.map((x,i)=>x+b[i]),
      sub=(a,b)=>a.map((x,i)=>x-b[i]),
      mul=(a,s)=>a.map(x=>x*s),
      dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),
      cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function feasible(A){
  const seen=A.map(()=>false);
  for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
    const x=cross(A[i],A[j]); if(!x.some(Boolean))continue;
    let y=A.map(a=>dot(a,x));
    if(y.some(v=>v>0)&&y.some(v=>v<0))continue;
    if(y.some(v=>v<0))y=y.map(v=>-v);
    y.forEach((v,k)=>{if(v>0)seen[k]=true;});
  }
  return seen.every(Boolean);
}
for(const s of [1,-1]){
  const g=[[1,s,2*s],[1,0,s],[1,0,0],[1,s,-s],[1,3*s,-2*s]],z=[[0,0,0]];
  for(const v of g)z.push(add(z.at(-1),v));
  const counts=[];
  for(let j=0;j<6;j++){
    const y=z.filter((_,i)=>j!==i);let n=0;
    for(let m=0;m<64;m++){
      let q=y.slice(1).map((a,i)=>sub(a,y[i])),k=0;
      const A=[...g,[0,1,0],[0,0,1],[0,1,-1]],v=[...q];
      while(q.length>1){
        q=q.slice(1).map((x,i)=>mul(sub(x,q[i]),(m>>k++&1)?1:-1));
        A.push(...q);v.push(...q);
      }
      if(!feasible(A))continue;
      n++;
      if(new Set(v.map(a=>a.join())).size!==10)throw Error("identical form");
    }
    counts.push(n);
  }
  const residues=[];
  for(const p of [3,5]){
    let n=0;
    for(let c=0;c<p;c++)for(let q=0;q<p;q++)for(let r=0;r<p;r++)
      if(new Set(z.map(v=>(dot(v,[c,q,r])%p+p)%p)).size<p)n++;
    residues.push(n);
  }
  console.log(s,counts,residues);
}
```

The exact span result concerns an interior six-prime pattern; Gilbreath's conjecture is still open.
