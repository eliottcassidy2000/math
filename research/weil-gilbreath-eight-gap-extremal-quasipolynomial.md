# Exact closed count of extremal eight-gap Gilbreath wheel shapes

The compact formula conjectured after the [exact interval reduction](https://github.com/eliottcassidy2000/math/blob/e9a9a22d6b75e127fb157e8b2c336058aa8c1a4c/research/weil-gilbreath-eight-gap-extremal-exact-linear-count.md) holds for every odd p≥11, including composite p in the modular model. For the normalized eight-gap shape and one fixed extremal phase, the exact count is
```
N(p) = (p² + 2εp − c)/48,
ε = +1 for p=1 mod 4, and −1 for p=3 mod 4;
c = 35 for p=5 or 7 mod 12, otherwise 3.
```
This replaces the O(p) error in the [phase-density result](https://github.com/eliottcassidy2000/math/blob/14d9e3eebe7c954b6b7c099a1c02c051b2af2b03/research/gilbreath-eight-gap-antipodal-extremal-phase-density.md) by exact residue-dependent coefficients. It does not count prime realizations. For example, the wrap endpoint B=p in the first p=1 mod 4 branch is kept.

## Finite certificate for every p, not numerical extrapolation

Put p=4l+y, y=1 or 3, split l=s+432t (0≤s<432) and X=z+6u (0≤z<6), and use the two interval branches in the linked reduction. Each candidate lower and upper bound for the integer A is an affine function of (t,u): all roundings leave the two variable coefficients integral. Enumerate the index of the winning lower bound and the winning upper bound, breaking ties by first index. Require their comparison inequalities and the nonempty interval condition. Each is a linear bound on u or a sign test on t. After solving for integer u, the bounds are still integer-affine in t: the nonzero coefficients of u in differences belong to {±1,±3,±4,±8,±9,±12}, and 432 is divisible by each of these times 6. The X limits are likewise integer-affine bounds on u.

In one winning cell the number of possible A values is affine in u and t. For that cell, compare the affine upper and lower bounds on u with each other (as well as the separate t sign tests). There are finitely many comparisons, and after their last possible root both the winning bounds and emptiness are fixed. The code certificates show the last possible change is below t=1 for all 864 classes (s,y); hence the sum over u is a polynomial in t of degree at most two for each class on t≥1. It follows that N(p) is such a polynomial on each of those classes, irrespective of what its coefficients turn out to be.

The proposed formula is also quadratic on each class because p mod 12 is constant there. The replay compares the two quadratics at t=1,2,3 and separately checks the boundary t=0 whenever p≥11. It cross-checks the cell sum against the original linked interval sum on the same values. Thus the checks are a finite polynomial identity certificate for the entire domain, not a fit guessed from a finite initial segment.

```js

const P=432, floor=Math.floor,ceil=Math.ceil;
// Branch entries: the affine B bounds, direction, and affine E,D bounds.
const branches={
3:[[2,2,3,2,0,2,1,4,3],[6,5,7,5,1,4,4,10,8]],
1:[[3,1,4,1,1,4,2,6,2],[7,2,8,2,0,6,1,12,3]]};
function cases(s,y,z){
 const out=[];
 // form v + w*t + c*u
 const f=(a,b,c=0)=>[a*s+b,a*P,c];
 const X=[z,0,6];
 const sub=(a,b)=>a.map((x,i)=>x-b[i]);
 const mul=(a,b)=>a.map(x=>x*b);
 const div=(a,d,round)=>{
  if(a[1]%d||a[2]%d)throw Error("nonintegral coefficient");
  return [round(a[0]/d),a[1]/d,a[2]/d];
 };
 for(const [b0,b1,b2,b3,up,e0,e1,d0,d1] of branches[y]){
  const low=[f(0,0),div(sub(f(b0,b1),X),2,ceil)];
  const high=[f(4,y-1),div(sub(f(b2,b3),X),2,floor)];
  const E=sub(f(e0,e1),mul(X,2)),D=sub(f(d0,d1),mul(X,2));
  if(up)low.push(E,div(D,3,ceil));else high.push(E,div(D,3,floor));
  for(let a=0;a<low.length;a++)for(let b=0;b<high.length;b++){
   const uL=[[ceil(((y===3?1:s+1)-z)/6),y===3?0:P/6]],uH=[[floor(((y===3?s:2*s)-z)/6),y===3?P/6:P/3]],test=[];
   function nonneg([v,w,c],k=0){
     v-=k;
     if(c===0){test.push([v,w]);return;}
     if(w%c)throw Error("period "+[v,w,c]);
     if(c>0)uL.push([ceil(-v/c),-w/c]);
     else uH.push([floor(-v/c),-w/c]);
   }
   for(let i=0;i<low.length;i++)if(i!==a)nonneg(sub(low[a],low[i]),i<a?1:0);
   for(let j=0;j<high.length;j++)if(j!==b)nonneg(sub(high[j],high[b]),j<b?1:0);
   const q=sub(high[b],low[a]);nonneg(q);
   out.push({uL,uH,test,q});
  }
 }
 return out;
}
const safe=(v,w)=>w ? Math.max(0,Math.floor(-v/w)+1) : 0;
function threshold(C){let t=0;for(const {uL,uH,test} of C){
 for(const [v,w] of test)t=Math.max(t,safe(v,w));
 const U=[...uL,...uH];
 for(const a of U)for(const b of U)t=Math.max(t,safe(a[0]-b[0],a[1]-b[1]));
 }return t;}
function val(C,t){let n=0;for(const {uL,uH,test,q:[a,b,c]} of C){
 if(test.some(([v,w])=>v+w*t<0))continue;
 const L=Math.max(...uL.map(([v,w])=>v+w*t)), H=Math.min(...uH.map(([v,w])=>v+w*t));
 if(L<=H)n+=(H-L+1)*(2*(a+b*t+1)+c*(H+L))/2;
 }return n;
}

function fast(p){
 const l=floor(p/4);let n=0;
 for(let X=(p%4===3?1:l+1);X<=(p%4===3?l:2*l);X++){
  const branches=p%4===3?[[2*l+2,3*l+2,false,2*l+1,4*l+3],[6*l+5,7*l+5,true,4*l+4,10*l+8]]:
  [[3*l+1,4*l+1,true,4*l+2,6*l+2],[7*l+2,8*l+2,false,6*l+1,12*l+3]];
  for(const [B0,B1,up,E,D]of branches){
    let lo=Math.max(0,ceil((B0-X)/2)),hi=Math.min(p-1,floor((B1-X)/2));
    if(up)lo=Math.max(lo,E-2*X,ceil((D-2*X)/3));
    else hi=Math.min(hi,E-2*X,floor((D-2*X)/3));
    n+=Math.max(0,hi-lo+1);
  }
 }return n;
}
function simple(p){return (p*p+2*(p%4===1?1:-1)*p-([5,7].includes(p%12)?35:3))/48;}



let maxT=0, tests=0;
for(const y of [1,3])for(let s=0;s<P;s++){
 const C=Array.from({length:6},(_,z)=>cases(s,y,z)).flat();
 const T=Math.max(threshold(C),1);
 maxT=Math.max(maxT,T);
 for(let t=0;t<=T+2;t++){
  const p=4*(s+P*t)+y;if(p<11)continue;
  const a=fast(p),b=val(C,t),c=simple(p);
  if(a!==b||b!==c)throw Error([p,a,b,c,T]);
  tests++;
 }
}
if(maxT!==1||tests!==3451)throw Error("certificate totals");

```

This is the same exact-state distinction used in the [rooted-cycle register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md): preserve the named phase and its endpoint conventions until after counting. The [binomial tail atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4e26799d53f252b9cdd58079db0890fc3d64b7e6/abstract-concepts/gilbreath-even-period-marked-phase-binomial-tail.md) concerns unrestricted parity-balanced shapes, while here the linear inequalities come from the eight-gap family.
