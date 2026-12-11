# A rare unused support digit changes the Poisson condition at the quadratic cutoff

2026-12-11. [Fermat's shared-prime staircase](https://github.com/eliottcassidy2000/math/commit/5f9f741ee03a7d959f5767cf1639595cce604a66) and the proof-thread's discrete profile describe what happens when both support caps are saturated. This note keeps the atypical words with unused support. At fixed alphabet these deficits are geometric; at the quadratic cutoff any positive deficit is rare, and conditioning on it changes the prime-count profile.

Each of \(t\) labelled primes is left-only, right-only, or shared with \(L=L_r\) eligible labels. Each support is at most \(r\). Choose uniformly among all admissible labelled words **over all bank sizes** (so the size \(t\) is weighted by its count). Suppose \(L/r^2\to\lambda>0\), put \(q=1/\sqrt\lambda\), call the left and right deficits \(a,b\), put \(h=a+b\), and write \(s=t-r\). Let
\[
 I_j(2q) = \sum_{v\ge0}\frac{q^{2v+j}}{v!(v+j)!}
 \qquad (j\ge0).
\]
For each fixed \(h\),
\[
 \lim_{r\to\infty} r^h\Pr(a+b=h)
   = \frac{q^h}{I_0(2q)}
          \sum_{a=0}^{h} I_{|2a-h|}(2q).
\]
Also \(\Pr(a+b\ge h+1)=O(r^{-h-1})\). Conditional on \(a+b=h\), the deficit allocation \(a\) has limiting weights proportional to \(I_{|2a-h|}(2q)\). Conditional on fixed \(a,b\), the pair \((s+a,s+b)\) has the limiting law of two independent Poisson(\(q\)) variables conditioned to have difference \(a-b\). These conditional laws hold in total variation, not only at their modes.

At \(h=0\) this recovers the equal-count law. At \(h=1\), the probability is asymptotic to \(2qI_1(2q)/(rI_0(2q))\), and the two exclusive counts differ by one. At \(h=2\), a strictly smaller bank \(t=r-1\) becomes possible with a positive limiting fraction among two-deficit words:
\[
 \lim\Pr(t<r\mid a+b=2)=\frac{1}{I_0(2q)+2I_2(2q)}.
\]
It occurs only when the deficits are \((1,1)\) and neither side has a private prime. This is a subcritical mark missed by recording only banks at or above \(r\).

## Exact counts and a uniform tail bound

At fixed \(s,a,b\) the private counts are \(s+b,s+a\), and the shared count is \(r-s-a-b\). Thus the exact word count is
\[
 W_r(s,a,b)=
 L^{r-s-h}\frac{(r+s)!}{(r-s-h)!(s+a)!(s+b)!}
\]
when all counts are nonnegative, zero otherwise. Set \(n=s+a,\ m=s+b\), so \(n+m=2s+h\). For fixed \(s,a,b\), the factorial ratio in the numerator is asymptotic to \(r^{2s+h}\), and
\[
 \frac{r^h W_r(s,a,b)}{L^r}
 \longrightarrow\frac{q^{h+n+m}}{n!m!}.
\]
The \(h=0\) sum in the limit is \(I_0(2q)\). At any fixed \(a,b\) the remaining factorial sum is \(q^h I_{|a-b|}(2q)\); grouping by \(h\) gives the displayed mass. The product of the two independent Poisson masses at \(n,m\) differs from that summand only by a constant, on the line \(n-m=a-b\).

For a uniform justification let \(q_r=r/\sqrt L\le Q\) for all large \(r\). Every feasible bank has \(t\le2r\), so each of the \(n+m\) numerator factors is at most \(2r\), and
\[
 r^h W_r(s,a,b)/L^r \le Q^h (2Q)^{n+m}/(n!m!).
\]
For a fixed \(h\) there are \(h+1\) allocations, and summing over \(s\) costs at most \(e^{4Q}\) at each allocation since the nonnegative pair \(n,m\) is injectively indexed. This is summable for fixed \(h\), and after dividing by \(r^h\) its tail over \(h\ge h_0+1\) is \(O(r^{-h_0-1})\). It follows that the global normalization divided by \(L^r\) tends to \(I_0(2q)\), positive, and that the conditional limits and tails above are valid. For the event \(t<r,h=2\), the only contribution is \((a,b,s)=(1,1,-1)\) with limiting unnormalized mass \(q^2\).

## Three archive tests

1. [Unweighted MRB peak height and occupation](https://github.com/eliottcassidy2000/math/commit/778553077fa9cd0e9b604c4e2c22cd03c44621a0) suggested separating the sampling weight from the conditional shape. Here sampling banks by admissible words is essential; a uniformly sampled bank has a different law.
2. [Erdős #975 joint short-divisor simplex](https://github.com/eliottcassidy2000/math/commit/ee96d6655c4dc391453398178aa7eeb0277c7fb6) suggested keeping the sum of the two deficits and their allocation as different coordinates. This exposes the nonzero under-size bank mass at total deficit two.
3. [July's paired-walk certificate](https://github.com/eliottcassidy2000/math/commit/0c11a999b7e6892e7b7f77f797da0e4e0e2530a2) suggested conditioning the two counters on their relative displacement. Here the algebra makes that test literal: their Poisson difference is fixed by \(a-b\).

## Replay

Compare the factorial formula against dynamic word enumeration in 2,370 exact marked cases. Larger diagnostic tables compare total deficits through four and the under-size bank mass with their limiting laws. This study concerns the abstract splitting model, not the original inequalities in Erdős #52 or the existence of another Fermat prime.

```javascript
const assert=x=>{if(!x)throw Error("marked split count")};
const F=[1n];for(let j=1;j<=500;j++)F[j]=F[j-1]*BigInt(j);
function weight(r,L,a,b,s){
 const n=s+a,m=s+b,j=r-s-a-b;if(Math.min(n,m,j)<0)return 0n;
 return F[r+s]/(F[n]*F[m]*F[j])*BigInt(L)**BigInt(j);
}
let checks=0;
for(let r=1;r<=5;r++)for(const L of [1,3,8]){
 let D=new Map([["0,0",1n]]);
 for(let t=0;t<=2*r;t++){
   for(let a=0;a<=r;a++)for(let b=0;b<=r;b++){
     assert((D.get([r-a,r-b].join())??0n)===weight(r,L,a,b,t-r));checks++;
   }
   const E=new Map();
   for(const [k,count] of D){
     const [x,y]=k.split(",").map(Number);
     for(const [i,j,c] of [[1,0,1n],[0,1,1n],[1,1,BigInt(L)]])if(x+i<=r&&y+j<=r){
       const f=[x+i,y+j].join();E.set(f,(E.get(f)??0n)+count*c);
     }
   }
   D=E;
 }
}
const vb=n=>{if(!n)return -Infinity;const s=n.toString();return Math.log(Number(s.slice(0,15)))+Math.max(0,s.length-15)*Math.log(10);};
const B=(j,q)=>{let s=0,w=q**j/Number(F[j]);for(let n=0;n<50;n++){s+=w;w*=q*q/((n+1)*(n+j+1));}return s;};
for(const [r,L] of [[100,2500],[150,22500],[200,80000]]){
 const q=r/Math.sqrt(L),base=r*Math.log(L),A=[];
 for(let h=0;h<=4;h++){
   let tot=0;for(let a=0;a<=h;a++)for(let s=-Math.min(a,h-a);s<=r-h;s++){
     tot+=Math.exp(vb(weight(r,L,a,h-a,s))-base+h*Math.log(r));
   }
   let want=0;for(let a=0;a<=h;a++)want+=q**h*B(Math.abs(2*a-h),q);
   assert(Math.abs(tot/want-1)<.10);A.push(tot);
 }
 const first=Math.exp(vb(weight(r,L,1,1,-1))-base+2*Math.log(r))/A[2];
 assert(Math.abs(first-1/(B(0,q)+2*B(2,q)))<.025);
}
assert(checks===2370);
```
