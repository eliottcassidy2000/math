# The complete scaled dyadic Frobenius exception table

December 10, 2026. [The signed prime-step Pell packets](https://app.slack.com/archives/C0CR5PHT4LR/p1796887457788229) and the [pure dyadic exception](harmonic_scaled_pure_dyadic_trace_packet_frobenius_exception_20261210.md) are two slices of one finite classification. For every positive coordinate scale s and **any finite nonempty bank of cyclotomic trace orders**, the table below gives every nonconstant Frobenius lift on the scaled monogenic order Z_2[x], x=2^sK. Constant lifts are exactly the included rational root selections when total degree is at most two. There are no nonconstant lifts at s≥3.

Use order n for the trace K=ζ_n+ζ_n^{-1}, with the rational orders 1,2,3,4,6 giving 2,−2,−1,0,1. The maps below give the image of the single generator x. Denominators 3 are integral in Z_2.

| Scale s | Selected orders | Nonconstant images |
|---|---|---|
| 1 | {1,2,3,6}, {1,3,6}, or {2,3,6} | ±(x²−10)/3 |
| 1 | {1,2,8} | ±(x²−12) |
| 1 | {3,6,8} | ±(x²−6) |
| 1 | {3,4,6} | ±(x²−2) |
| 1 | {1,3,4} | (12+4x−x²)/3, (x²−4x)/3 |
| 1 | {2,4,6} | (−12+4x+x²)/3, (−4x−x²)/3 |
| 1 | {1,4,6} | x²−4x+4, −x²+4x |
| 1 | {2,3,4} | −x²−4x−4, x²+4x |
| 2 | {1,2,3}, {1,2,6}, or {1,2,3,6} | ±(x²−40)/3 |
| 2 | {1,2,12} | ±(x²−56) |

In particular at scale one a missing ramified predecessor can sometimes be bypassed by a rational image subset. The complete phenomenon involves just fourteen (packet, scale) pairs, and has two lifts in each case.

## Why the search is finite

Let h(x) represent a lift, degree less than the board degree D, and H(t)=h(2^s t)/2^s. The special fibre is F_2[x]/x^D, so h≡x² mod2. Hence each nonconstant coefficient of H is even. The constant is also integral, since evaluating on any chart gives an integral trace root and the other terms are integral. Therefore *all* H-values must be integral trace roots congruent to one fixed rational integer mod 2 in the algebraic integral closure.

Any trace congruent to a rational integer mod 2 is one of the five rational traces. To prove this, decompose ζ=ξη into its odd-order and 2-power roots. If the reduced trace is 0, then the odd-order reduction satisfies ξ=1; if it is 1, the odd-order part is a primitive cube root. In the first case any 2-power order at least 8 has trace valuation strictly between zero and one, so cannot be congruent mod2 to a rational integer. In the second case compare to the rational trace −1 of ξ. The difference factors as
    (ξη−ξ)(1−(ξ²η)^(−1)).
The second factor is a unit by its odd-order reduction. If η has order at least 4, the first has valuation less than one, so again the trace cannot be congruent to a rational integer of the prescribed odd parity. The remaining roots yield exactly the five stated traces.

Thus the possible normalized outputs are subsets either of {−2,0,2} or of {−1,1}. If u distinct values are used, h is annihilated by their scaled monic polynomial of degree u. Reduction implies x^(2u)=0 in the scaled special fibre. For a nonconstant lift this gives 3≤D≤2u≤6: in degree ≤2, if two values are used there must be two rational charts, whose two-root fibre-product order has only constant Frobenius selections. Any order of degree at most six has φ(n)≤12 (apart from n=1,2 handled directly), hence n≤288 by φ(n)≥sqrt(n/2). The latter inequality follows by multiplying φ(p^e)≥sqrt(p^e) on odd primary factors and allowing a factor 1/sqrt(2) at two.

For these small orders, each trace polynomial is also irreducible over Q_2, so assigning one rational value per chart is exhaustive. Indeed the odd parts are 1,3,5,7,9,11,13,15,21. In each case 2 and −1 generate the odd unit group, as checked directly. At two the entire 2-power cyclotomic group is inertia, independently of the odd-order unramified Frobenius. Their image modulo simultaneous inversion is therefore transitive on the trace roots.

## Exact interpolation replay

For each of the 48 possible small packets passing the rational-image and dimension filters, the following replay assigns each chart one of the finite rational images of matching parity. There is a unique rational interpolant H. When D≥3, the required odd quadratic coefficient of h determines the scale exactly: s=v_2(H_2). The remaining test is v_2(H_j)+s(1−j)≥1 for every j≠2. Hence a single finite enumeration tests *all scales*, without a cutoff on s. As every image is a selected trace root, an interpolant passing these conditions actually defines the lift.


```js

const deg=a=>a.length-1;
function rem(a,b){
 const t=a.slice();
 for(let j=deg(t);j>=deg(b);--j){ const c=t[j]; for(let i=0;i<b.length;i++)t[j-deg(b)+i]-=c*b[i]; }
 return Array.from({length:deg(b)},(_,i)=>t[i]||0n);
}
function div(a,b){
 const t=a.slice(), q=Array(deg(a)-deg(b)+1).fill(0n);
 for(let j=deg(t);j>=deg(b);--j){const c=t[j];q[j-deg(b)]=c;for(let i=0;i<b.length;i++)t[j-deg(b)+i]-=c*b[i];}
 if(t.some(x=>x))throw Error("inexact polynomial division");return q;
}
const Phi=[null],D=[[2n],[0n,1n]];
for(let n=1;n<=288;n++){let f=Array(n+1).fill(0n);f[0]=-1n;f[n]=1n;for(let d=1;d<n;d++)if(n%d===0)f=div(f,Phi[d]);Phi.push(f);}
for(let n=2;n<=6;n++){let f=[0n,...D[n-1]];D[n-2].forEach((v,i)=>f[i]-=v);D.push(f);}
const polys=new Map([[1,[-2n,1n]],[2,[2n,1n]]]);
for(let n=3;n<=288;n++){let d=deg(Phi[n])/2;if(d>6)continue;let f=Array(d+1).fill(0n);f[0]=Phi[n][d];for(let j=1;j<=d;j++)D[j].forEach((v,i)=>f[i]+=Phi[n][d+j]*v);polys.set(n,f);}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function Q(a,b=1n){if(!a)return [0n,1n];if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return[a/g,b/g];}
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d),mul=([a,b],[c,d])=>Q(a*c,b*d), neg=([a,b])=>[-a,b];
function val(n){if(!n)return Infinity;let a=0;while(n%2n===0n){n/=2n;a++;}return a;}
const v=([a,b])=>val(a)-val(b),F=x=>String(x[0])+(x[1]===1n?"":"/"+x[1]);
function inv(M){let n=M.length,A=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>+(i===j)).map(BigInt)].map(x=>Q(x)));
 for(let i=0;i<n;i++){let j=A.findIndex((r,j)=>j>=i&&r[i][0]);if(j<0)throw Error("singular");[A[i],A[j]]=[A[j],A[i]];let p=[A[i][i][1],A[i][i][0]];A[i]=A[i].map(x=>mul(x,p));for(let j=0;j<n;j++)if(j!==i){let a=A[j][i];A[j]=A[j].map((x,k)=>add(x,neg(mul(a,A[i][k]))));}}
 return A.map(r=>r.slice(n));}
const root=new Map([[1,2n],[2,-2n],[3,-1n],[4,0n],[6,1n]]);
const seen=[],out=[];const orders=[...polys.keys()];
function test(I,n){
 if(n<3)return;
 const vals=I.filter(j=>root.has(j)).map(j=>root.get(j));
 const choices=[vals.filter(x=>x%2n===0n),vals.filter(x=>x%2n!==0n)].filter(a=>a.length>=2&&2*a.length>=n);
 if(!choices.length)return;
 const M=Array.from({length:n},(_,k)=>I.flatMap(j=>rem([...Array(k).fill(0n),1n],polys.get(j))));
 const U=inv(M[0].map((_,j)=>M.map(r=>r[j])));
 seen.push(I);
 for(const ch of choices){
   const go=a=>{
     if(a.length<I.length){for(const x of ch)go([...a,x]);return;}
     if(new Set(a).size<2||2*new Set(a).size<n)return;
     let B=I.flatMap((j,k)=>[a[k],...Array(deg(polys.get(j))-1).fill(0n)]);
     let H=U.map(row=>row.reduce((s,t,j)=>add(s,mul(t,Q(B[j]))),Q(0n)));
     let s=v(H[2]);
     if(!Number.isFinite(s)||s<1||H.some((x,j)=>j!==2&&v(x)+s*(1-j)<1))return;
     const h=H.map(([a,b],j)=>F(s*(1-j)>=0?Q(a<<BigInt(s*(1-j)),b):Q(a,b<<BigInt(s*(j-1)))));
     out.push({I,s,H:H.map(F),h});
   }; go([]);
 }
}
function subsets(i,I,n){test(I,n);for(let j=i;j<orders.length;j++){let x=orders[j],d=deg(polys.get(x));if(n+d<=6)subsets(j+1,[...I,x],n+d);}}
subsets(0,[],0);

if(seen.length!==48 || out.length!==28) throw Error("unexpected census");
console.log(out);

```

## What even the complete Frobenius bank fails to read

In each nonconstant row the two lifts use the **same pair of rational marks**, exchanging their assignments. Thus their common generic kernel is exactly the ideal of tuples supported on all remaining charts, including any third rational chart. This follows by applying a polynomial a(x) to either generator image: both lifts read exactly a(x_u), a(x_v), and each uses both values. Every iterated lift is constant after two applications, as substituting either of the two rational images into its own polynomial gives the same value. The pair does recover the normalized first difference (a(x_v)−a(x_u))/(x_v−x_u) between those rational marks, by dividing the paired Frobenius readings in the normalization before reduction. It cannot recover a value on a third chart, even if one retains all such comparisons and higher congruence digits. In particular an actual trace or conductor-based reading is necessary on the invisible charts. This agrees with [Euler's independent census](https://app.slack.com/archives/C0CR5PHT4LR/p1796887702345299); the joint-kernel interpretation is an additional consequence.

These are local polynomial-order comparisons, not global shtuka data. The exceptional scales encode the individual evaluation separations and cannot be inferred from the rational fields or a resultant valuation alone.
