# A closed census for all marked deck planes

The [ruling census](https://github.com/eliottcassidy2000/math/blob/77c934fc28e404b4b63fe7fc7444dc238e1b1688/05-knowledge/results/hadamard_doubled_triangle_two_elliptic_ruling_census_20261212.md) gives the only inputs needed to count every p-primary Smith type for connected marked elementary deck planes of the doubled triangle at p>=5. In particular the count now does not enumerate the roughly p^4 projective lines.

Give a point of the quadric color i=0,1,2 according to its local order 4,6,8. Let n_i be the point counts. Define H to count all directions of order at least 6, and D to count all directions of order 8. Then
```
(n0,n1,n2) = (#quadric-H, H-D, D).
```
The quadric count is (p+1)^2 in the split case, p²+1 otherwise. For p>=7 the projective gate formula is `H=p+1-3 chi(-1) a1-3 chi(-1)(1+chi(-3))` using the elliptic trace in the linked proof; at p=5 use H=0. The last count D is 0 or 48 by the cubic/square gate.

In the split case record a ruling profile as (c,h,d,b): c lines **in one ruling** having h order-at-least-6 points, d of them order 8, and group generator count b. The two rulings have the same profiles by a signed-coordinate reflection. The first note gives these profiles from two elliptic traces and the two ruling lines through one marked point when D=48. At a nonsplit prime the profile list is empty.

Here are all multiplicities and valuations. In each row turn (b,e) into multiplicities of (p,p²) by (2b-e,e-b), and combine equal pairs.

* **Ruling:** each profile gives 2c lines, b as recorded, e=4p+2+2(h+d).
* **Tangent at color i:** n_i(p+1-2 eps) lines, b=2p-1, e=2p+2+2i, with eps=1 if split and 0 if nonsplit.
* **Secant with colors i,j:** set B(x,i,j)=x_i x_j for i!=j and binomial(x_i,2) otherwise. There are
  `B(n,i,j) - 2 sum_profiles c B((p+1-h,h-d,d),i,j)`
  such lines. They have b=2p-2 and e=2p+4+2i+2j.
* **External:** the remaining lines out of (p²+1)(p²+p+1), b=2p-2, e=2p.

Proof: every pair of distinct rational quadric points spans exactly one secant, unless that span lies in a ruling. Each ruling pair is subtracted once, giving the secant formula. At a specified point exactly p+1 lines in the tangent plane run through the point, with the two ruling lines to remove only in the split case. Everything else is external. This is a local-to-global count: the point colors and the geometric incidence loss are kept separate, then recombined, not averaged.

At 23 there are no color-1 or color-2 points. All 48 ruling lines have type (80,7); the entire 293,090-plane census has just four Smith types. At 13 the 31,110 marked planes have eight types. At 439 the 1,128 deepest secants all carry the largest valuation, so type (862,14) has exactly that multiplicity. At a split eighth-read prime, the 48 deepest points contribute 48 flagged lines per ruling but their mutual pair count is still 1128: the ruling subtraction is zero for pairs of color 2.

The replay below compares the census to independent direct enumeration of every marked row plane at 5,7,11,13,17,19,23. The direct check uses the established rank-zero generator formula; it checks the incidence census, not the original Smith elimination.

```js
const run=p=>{
const m=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2))),chi=x=>m(x)===0?0:sq.has(m(x))?1:-1;
const split=chi(3)===1;
const read=([a,b,c,s])=>{const x=m(a*a),y=m(b*b),z=m(c*c),S=m(x+y+z),P=m(x*y+x*z+y*z);return m(3*S+4*s*s)?-1:P?0:m(2*S**3+3*x*y*z)?1:2;};
let a0=0,a1=-chi(3);for(let x=0;x<p;x++){a0-=chi(x*x*x+1);a1-=chi(3*(x**4-x*x+1));}
let Q=split?(p+1)**2:p*p+1,H=p===5?0:p+1-3*chi(-1)*a1-3*chi(-1)*(1+chi(-3)),D=0;
const n=[Q-H,H-D,D];
let profiles=[];
if(split&&p%12===1){const n1=(2*p-10+4*a0)/3,n4=(p-23-9*a1-4*a0)/12;profiles=[[6,1,0,4*p-1],[n1,1,0,4*p-4],[n4,4,0,4*p-4],[p-5-n1-n4,0,0,4*p-4]];}
if(split&&p%12===11){const n2=H/2;profiles=[[n2,2,0,4*p-5],[p+1-n2,0,0,4*p-5]];}
const pred={},add=(T,b,e,k)=>{if(!k)return;const key=[2*b-e,e-b].join(",");T[key]=(T[key]||0)+k;};
const pair=(a,i,j)=>i===j?a[i]*(a[i]-1)/2:a[i]*a[j];
let total=(p*p+1)*(p*p+p+1);
for(const [count,h,d,b] of profiles){add(pred,b,4*p+2+2*(h+d),2*count);total-=2*count;}
for(let i=0;i<3;i++){
 let t=n[i]*(p+1-(split?2:0));add(pred,2*p-1,2*p+2+2*i,t);total-=t;
 for(let j=i;j<3;j++){let s=pair(n,i,j);for(const [count,h,d]of profiles)s-=2*count*pair([p+1-h,h-d,d],i,j);
 add(pred,2*p-2,2*p+4+2*(i+j),s);total-=s;}
}
add(pred,2*p-2,2*p,total);
const brute={};
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
const col=[];for(let t=i+1;t<4;t++)if(t!==j)col.push([0,t]);for(let t=j+1;t<4;t++)col.push([1,t]);
for(let k=0;k<p**col.length;k++){
 const R=[Array(4).fill(0),Array(4).fill(0)];R[0][i]=R[1][j]=1;
 for(const [c,[r,t]]of col.entries())R[r][t]=Math.floor(k/p**c)%p;
 const z=[R[1],...Array.from({length:p},(_,h)=>R[0].map((x,i)=>m(x+h*R[1][i])))].map(read);
 const h=z.filter(x=>x>=0),e=2*p+h.reduce((s,i)=>s+2+2*i,0);
 const b=h.length===p+1?(p%12===11?4*p-5:h.length&&h.filter(x=>x>0).length===1&&isAxis(R,read,p,m)?4*p-1:4*p-4):h.length===1?2*p-1:2*p-2;
 add(brute,b,e,1);
}
}
if(new Set([...Object.keys(pred),...Object.keys(brute)]).size!==Object.keys(pred).length||Object.keys(pred).some(k=>pred[k]!==brute[k]))throw Error(JSON.stringify({p,pred,brute}));
return pred;};
function isAxis(R,read,p,m){return [R[1],...Array.from({length:p},(_,h)=>R[0].map((x,i)=>m(x+h*R[1][i])))].some(v=>v.slice(0,3).filter(Boolean).length===1&&read(v)===1);}

for(const p of [5,7,11,13,17,19,23])console.log(p,run(p));
```
