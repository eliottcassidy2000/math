# The exact omission host has a logarithmic boundary correction

This sharpens the [rational-shore phase limit for the shared #600/#1033 omission host](https://github.com/eliottcassidy2000/math/blob/5f37ae0e03f26e239af7d86f5e6d4e867ce13645/research/heraclitus-erdos-omission-rational-shore-exception-density.md). The phase inequalities near their boundaries must not be used as a finite oracle. For the exact integer quota problem on n by 2n shores, let S(n) count first-block apex counts with optimum spread three. Then

    S(n) = (5/6)n² − (8/9)n log n + O(n).

In particular an O(n) finite correction to the limiting quadratic count cannot be right. The missing term comes from the small end of the first width-two band and its reflected counterpart. We also give an exact O_(p,q,u,v)(n log n) comparison algorithm for every fixed rational-shore family b=pn+u,c=qn+v. Neither result decides the unrestricted Erdős problems.

## Why the exact boundary follows a hyperbola

Use the [exact aggregate interval theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/43f96cb43704991d65e511cac4ede17e908dcdf9/abstract-concepts/erdos-rectangular-page-spread-single-interval.md). For n by 2n write a=2nk+nm+r, m∈{0,1}, 0≤k,r<n. Its low quotas are U=2k+m,V=k, its high-type populations are r and s=nm+r, and its page baseline is B=a−U−V.

The first width-two band [B−2,B] sets the low–low aggregate to zero. Its mixed blocks then fit exactly when U≤s and V≤r. Its high–high aggregate equals

    H = a−(n−r)U−(2n−s)V = r(3k+m+1)−nk(2−m).

Its lower bound H≥0 is the only further condition. Indeed H≤r(U+1)≤r(s+1)≤2rs when s>0. If s=0, U=0 is mandatory and then H=0; similarly when r=0. Thus the exact high–high threshold in r is nk(2−m)/(3k+m+1).

The open phase band instead requires r>n(2−m)/3 and the corresponding open capacity inequalities. The capacity tests differ from the exact U≤s and V≤r by bounded shifts in k for each r: directly their respective inequalities are U+r/n<s and U+r/n<2r. This changes the count by only O(n). In phase coordinates (r/n,k/n) the two areas are ∫_(2/3)^1 u/2 du=5/36 and ∫_(1/3)^1 u du=4/9. The phase count is therefore (7/12)n²+O(n) by elementary grid counts along the straight boundaries.

For each m the allowed strip newly added by H≥0 has thickness

    n(2−m)/3 − nk(2−m)/(3k+m+1) = 2n/[3(3k+m+1)].

For k between a fixed large constant and n/100 this entire added strip is within the exact capacity bounds; for k below the constant it costs O(n) total. For k≥n/100 the added strip is O(1) wide and changes the total by O(n). Summing the harmonic expression over the intermediate range and adding rounding errors gives (2/9)n log n per m. Thus the exact first-band count is (7/12)n²+(4/9)n log n+O(n).

## The other band adds the same logarithm, not a different one

Except when a shore remainder vanishes (O(n) values), replace a by 2n²−a and every omission n_ij by 1−n_ij. The balance types flip. Under this transformation the second original band [B−1,B+1] has new low–low omission bounds [−2,0], mixed [−1,1], high–high [0,1]. Treat these signed entries just as a comparison of integer interval bounds, not as a valid unsigned omission table.

For the reflected aggregate let X be the low–low total. Then X≤0, so the mixed totals are at least the low-row and low-column totals, and the high–high total is H+X≤H. Necessarily U≤s,V≤r,H≥0 as in the first band. Conversely choose X=0. The mixed totals fit, and when U<s (or V<r), the high–high total fits rs by H≤r(U+1) (or H≤s(V+1)). The exceptional equalities U=s and V=r each lie on one grid line per m, so contribute only O(n). This proves equality of the two band counts up to O(n).

The overlap is O(n): first-band capacity implies t≤min(x,y)+O(1/n), and reflected capacity implies t≥max(x,y)−O(1/n). Thus x−y must be O(1/n); on each of the two phase pieces x=r/n and y=(m+r/n)/2, only O(1) choices of r qualify. Bands with baseline offset ≤−3 fail on low–low. The offset-0 band can occur only when a remainder vanishes: otherwise one high row needs at least c+s omissions, exceeding its quota. No larger offset fits the page mean. Subtracting both bands from the full first block yields the announced logarithmic correction.

## An exact sweep for fixed rational shores and offsets

Set b=pn+u,c=qn+v and enumerate a0=0,...,pqn−1 with a0<bc. Along each progression a=a0+pqn k with 0≤a<bc,

    floor(a/b)=qk+floor((a0−qu k)/b),
    floor(a/c)=pk+floor((a0−pv k)/c).

Each final floor takes only O_(p,q,u,v)(1) values along this line because k=O(n). Split at their changes; binary search finds the endpoint of each resulting range. Inside a range, quotas and both type populations are affine in k. The page mean relative to B is t−x−y in (−2,1), so the only candidate lower endpoints of a width-two interval are B+l, l∈{−3,−2,−1,0}. The four product block capacities and the two low totals are quadratic on a range. For each l impose all sixteen comparisons from the lower and upper bounds of the aggregate x-interval, together with the four individual block comparisons. Every comparison is a quadratic inequality in k. Split at its discrete turning point, binary-search on the two monotone pieces, and intersect and union the resulting integer intervals. The maximum number of intervals per range is absolute because the constraint list has fixed size. Count the union over all four l, and subtract from bc. The algorithm costs O_(p,q,u,v)(n log n) exact integer comparisons (values have O(log n) bits). This avoids visiting all O(n²) apex counts.

At n=800 and ratio 1:2, the exact spread-three counts at offsets −3,−2,−1,0,1,3,4 are 595028,736552,578248,525858,738088,615154,633406, respectively. In particular D=0 gives 525858/1280000, not the open-band proxy in the earlier phase note. The replay checks 60,264 total instances across 243 rectangles against the exact per-a aggregate test. These are omission-host results, with no extremality assertion for other graph constructions.

```js
const got=(()=>{
function limits(a,b,c,u,v,l) {
 const B=[b-(a-b*u),a-b*u], C=[c-(a-c*v),a-c*v],U=B[0]*u,V=C[0]*v,F=[];
 const L=[],H=[];
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){let n=B[i]*C[j],lo=n*Math.max(0,l+i+j),hi=n*(l+2+i+j);L.push(lo);H.push(hi);F.push(lo-hi);}
 const A=[L[0],U-H[1],V-H[2],L[3]-a+U+V],E=[H[0],U-L[1],V-L[2],H[3]-a+U+V];
 for(let x of A)for(let y of E)F.push(x-y);return F;
}
function valid(a,b,c){return [-3,-2,-1,0].some(l=>limits(a,b,c,Math.floor(a/b),Math.floor(a/c),l).every(x=>x<=0));}
function merge(A){A.sort((a,b)=>a[0]-b[0]);let z=[];for(let [l,r] of A){if(z.length&&l<=z.at(-1)[1]+1)z.at(-1)[1]=Math.max(r,z.at(-1)[1]);else z.push([l,r]);}return z;}
function mono(f,l,r) {
 if(f(l)<=0&&f(r)<=0)return [[l,r]];
 if(f(l)>0&&f(r)>0)return [];
 if(f(l)<=0){let k=last(l,r,x=>f(x)<=0);return [[l,k]];}
 let k=last(l,r,x=>f(x)>0);return [[k+1,r]];
}
function last(l,r,test){while(l<r){let m=Math.floor((l+r+1)/2);if(test(m))l=m;else r=m-1;}return l;}
function allowed(f,l,r,a,b){
 if(l===r)return f(l)<=0?[[l,r]]:[];
 if(!b)return mono(f,l,r);
 let t=Math.ceil(-a/b);
 return t>l&&t<r?merge([...mono(f,l,t),...mono(f,t,r)]):mono(f,l,r);
}
function count(p,q,u,v,n){
 const b=p*n+u,c=q*n+v,step=p*q*n;let out=0;
 for(let t=0;t<step&&t<b*c;t++){
  const K=Math.floor((b*c-1-t)/step),f=k=>Math.floor((t-q*u*k)/b),g=k=>Math.floor((t-p*v*k)/c);
  for(let lo=0;lo<=K;){
   const i=f(lo),j=g(lo),hi=last(lo,K,k=>f(k)===i&&g(k)===j);let all=[];
   for(let l=-3;l<=0;l++){
    const bad=k=>limits(t+step*k,b,c,q*k+i,p*k+j,l),F=bad(0),G=bad(1),H=bad(2);let R=[[lo,hi]];
    for(let k=0;k<F.length&&R.length;k++){
      const a=G[k]-F[k],b=H[k]-2*G[k]+F[k],f=x=>F[k]+a*x+b*x*(x-1)/2;
      R=R.flatMap(([l,r])=>allowed(f,l,r,a,b));
    }
    all.push(...R);
   }
   for(let [l,r] of merge(all))out+=r-l+1;
   lo=hi+1;
  }
 }
 return b*c-out;
}
let tested=0,rect=0;
for(let p=1;p<=3;p++)for(let q=1;q<=3;q++)for(let u of [-2,0,2])for(let v of [-2,0,2])for(let n of [4,7,11]){
 const b=p*n+u,c=q*n+v;let d=0;
 for(let a=0;a<b*c;a++){d+=+!valid(a,b,c);tested++;}
 const z=count(p,q,u,v,n);if(z!==d)throw Error([p,q,u,v,n,z,d]);rect++;
}
return {tested,rect,cases:[-3,-2,-1,0,1,3,4].map(v=>[v,count(1,2,0,v,800)])};})();
if(JSON.stringify(got)!=="{\"tested\":60264,\"rect\":243,\"cases\":[[-3,595028],[-2,736552],[-1,578248],[0,525858],[1,738088],[3,615154],[4,633406]]}")throw Error(JSON.stringify(got));
```
