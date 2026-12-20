# The exact five-fixed-read staircase optimum is consecutive

In the same-location bulk derivative model, the best fixed set of at most five named sites has dimensionless total-variation slope

```
9/16 + (7/9) C + (64/27) C² = 1.2670683427686…,
C = 4/π².
```

The **only** maximizing layout, up to translating the marked active/inactive lattice or reflecting it, is five consecutive sites with types A–I–A–I–A. The lower bound is [Hardy's consecutive witness](https://github.com/eliottcassidy2000/math/blob/160a5335c8272a2229221c676d9ecbc0602f23d0/research/hardy-staircase-five-read-fixed-and-feedback-witnesses.md). [Heraclitus's trace bound](https://github.com/eliottcassidy2000/math/blob/a3a369e54b9814214cbd94472d2e33dbb5168eea/research/heraclitus-staircase-five-read-fixed-trace-gap.md) was already sufficient to separate fixed and feedback. The new part here is a complete upper certificate for the **fixed** problem over arbitrary integer separations: every other layout is at most **1.265548888890**. A set with fewer than five names can be padded to five by adding arbitrary readouts; since projection cannot increase TV, pad it to some nonwinning five-set to get a strict bound.

## A proof by 138 interval boxes, not a strip search

List the sites in increasing order. Choose the starting type and parities of the four positive successive gaps, giving 32 cases. Each gap initially ranges through either all odd positive integers or all even positive integers. For an interval box of gaps, every reciprocal cross-sheet difference lies in an interval obtained by summing its intervening gaps and taking reciprocal endpoints. Infinity gives a reciprocal endpoint of zero, so these boxes cover arbitrarily separated names without a cutoff assumption.

Use the [odd-order minor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). The first-order score is the sum of active signs, minus C times a squared reciprocal difference times the sign product for each AAI triple, plus C² times the squared area times the sign product for the all-site quintic if there are three active and two inactive sites. The normalized TV is half the uniform average absolute score. Simultaneous sign reversal negates the score, so site 5 can be fixed to positive and just 16 sign assignments used.

Bound each term by arithmetic on closed intervals, then sum the upper absolute values. If a gap is not yet fixed, choose the least lower bound among the open gaps and split off that single value; the remaining gap is still unbounded. The exact replay below uses outward-rounded integers at scale 10¹² and the enclosing interval 0.40528≤C≤0.40529 (already implied by 3.14159<π<3.14160). It closes 84 nonwinning boxes, isolates exactly one winning singleton, and never has to split off a gap larger than 3. The lower endpoint of C in Hardy's polynomial already yields slope greater than 1.267, which separates the winner from all closed boxes. This gives an infinite-geometry result through a small finite proof. It does not claim an unrestricted adaptive five-read optimum or say anything about prime adjacency. For actual TV in the bulk clock, multiply the dimensionless slope by the corrected full squared amplitude times |λ|/m.

## Integer replay

```js
const T=10n**12n;
const flo=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cei=(x,y)=>-flo(-x,y);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{const q=a.flatMap(x=>b.map(y=>x*y));return [flo(min(q),T),cei(max(q),T)];};
const sq=a=>{const l=a[0]*a[0],u=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:flo(min([l,u]),T),cei(max([l,u]),T)];};
const C=[40528n*T/100000n,40529n*T/100000n], threshold=1267n*T/1000n;
let n=0,closed=0,winner=0,best=0n,split=0;
function upper(g,A,B){
 const R={};for(const a of A)for(const b of B){let l=0,u=0;for(let k=Math.min(a,b);k<Math.max(a,b);k++){l+=g[k][0];u+=g[k][1];}const z=[u===Infinity?0n:flo(T,BigInt(u)),cei(T,BigInt(l))];R[a+','+b]=a>b?z:neg(z);}
 const b=(i,j)=>R[i+','+j], q=[];
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(const j of B)
 q.push([[A[i],A[k],j],neg(mul(C,sq(sub(b(A[i],j),b(A[k],j)))))]);
 if(A.length===3&&B.length===2){const [a,c,d]=A,[j,l]=B;const D=sub(mul(sub(b(c,j),b(a,j)),sub(b(d,l),b(a,l))),mul(sub(b(d,j),b(a,j)),sub(b(c,l),b(a,l))));q.push([[0,1,2,3,4],mul(sq(C),sq(D))]);}
 let s=0n;for(let h=0;h<16;h++){const a=BigInt(A.reduce((x,i)=>x+(h>>i&1?-1:1),0))*T;let z=[a,a];for(const [w,v] of q){let e=1;for(const k of w)if(h>>k&1)e=-e;z=plus(z,e===1?v:neg(v));}s+=max([-z[0],z[1]]);}return cei(s,32n);
}
function close(g,A,B){
 n++;
 if(A.join()==="0,2,4"&&g.every(a=>a[0]===1&&a[1]===1)){winner++;return;}
 const y=upper(g,A,B);
 if(y<threshold){closed++;best=max([best,y]);return;}
 let i=-1;for(let j=0;j<4;j++)if(g[j][1]===Infinity&&(i<0||g[j][0]<g[i][0]))i=j;
 if(i<0||g[i][0]>7)throw Error("unclosed "+JSON.stringify({g,A}));
 const p=g[i][0];split=Math.max(split,p);const h=g.slice();h[i]=[p,p];close(h,A,B);h[i]=[p+2,Infinity];close(h,A,B);
}
for(let m=0;m<32;m++){const p=m&1, lo=Array.from({length:4},(_,i)=>(m>>(i+1)&1)?1:2);let a=p,A=[],B=[];for(let k=0;k<5;k++){(a%2?B:A).push(k);a+=lo[k]??0;}close(lo.map(x=>[x,Infinity]),A,B);}
if(n!==138||closed!==84||winner!==1||split!==3||best!==1265548888890n)throw Error("certificate");
console.log(n,closed,winner,split,String(best),String(T));
```
