# The two adjacent skew overlaps are coupled, but the outer overlap is not

[Shannon's geometric progression of seed states](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md) and [Heraclitus's outer-only example at 67](https://github.com/eliottcassidy2000/math/blob/76d557990b16dd3902e06293ac7c5b7795b558d0/research/heraclitus-chan-pak-tribonacci-irreducible-cubic-period-loss.md) give an exact description of what the three one-clock counts forget.

Let p≡1 mod 3 be irreducible with maximal allowed tribonacci period M/3, M=p²+p+1. Write the three reads as Tr(x), Tr(rx), Tr(r²x), where x follows a single projective clock in point-coset i and r=v_IP/v_II. Exclude primes where a seed vanishes or r is scalar. Since r has degree three, the reads are independent, so the pairwise common zeros are distinct and there is no triple zero.

In the order (II–IP, II–PP, IP–PP), the three intersection points have representatives
```
q = r^p−r^(p²)
q·(Tr(r)−r)
q/r
```
respectively. Indeed Tr(q)=Tr(rq)=0 by cyclic cancellation, the second representative is (r²)^p−(r²)^(p²), and multiplying the third by r recovers q. Each pair has one simultaneous zero iff the displayed point is in coset i, otherwise none. The coset of q itself can be evaluated by the norm; its norm is a signed cubic Vandermonde and its square is the discriminant of r.

If Norm(r) is a cube (all three clocks use the same coset), the first and third entries must agree. All four allowed patterns actually occur for these seeds:
```
(0,0,0): 97
(0,1,0): 67
(1,0,1): 313
(1,1,1): 37
```
When the adjacent overlaps occur, the outer pair overlaps too iff Norm(Tr(r)−r) is a cube. In terms of the elementary symmetric coefficients of r this extra mark is simply e₁e₂−e₃: the three conjugate factors are the sums of pairs of conjugates. For r in a nontrivial norm coset the two adjacent intersection points lie in distinct cosets, so at most one adjacent overlap appears. By inclusion–exclusion, simultaneous avoidance is M/3 minus the sum of the three one-clock counts plus the three pair indicators. The formula is for first-digit divisibility, not lifted overlap or Chan–Pak attainment.

Replay: identify a companion state (a,b,c) with a+(c−b)θ+bθ². Extraction of a equals Tr((8−5θ+θ²)x)/22, so the clock starts at (8−5θ+θ²)v_II up to a scalar. The following test independently scans all phases and checks the predicted pair incidence at all ten irreducible primes below 350 with maximal allowed period and p≡1 mod 3.

```js
const replay = function check(){
const out=[];
for(let p=7;p<350;p+=6){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
const mod=x=>(x%p+p)%p;if(Array.from({length:p},(_,x)=>x).some(x=>mod(x**3-x*x-x-1)===0))continue;
const mul=(u,v)=>{const t=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]=mod(t[i+j]+u[i]*v[j]);for(let j=4;j>=3;j--)for(let s=1;s<=3;s++)t[j-s]=mod(t[j-s]+t[j]);return t.slice(0,3)};
const pow=(u,n)=>{let a=[1,0,0];while(n){if(n%2)a=mul(a,u);u=mul(u,u);n=Math.floor(n/2)}return a};
const sub=(a,b)=>a.map((x,i)=>mod(x-b[i]));
const M=p*p+p+1, L=M/3;
let ord=L;
for(let d=2;d<=L;d++)if(L%d===0)while(ord%d===0&&pow([0,1,0],ord/d).join()==="1,0,0")ord/=d;
if(ord!==L)continue;
const v=[81281,94856,95481].map(mod),w=[82467,96660,97335].map(mod),z=[83673,98496,99225].map(mod);
if([v,w,z].some(x=>x.every(a=>!a)))continue;
const r=mul(w,pow(v,p**3-2)),r2=mul(r,r);
if(mul(v,r2).join()!==z.join())throw Error("geometric progression");
const trCube=x=>pow(x,(p**3-1)/3)[0],tag=trCube(r), x0=mul([8,mod(-5),1],v);
const q1=sub(pow(r,p),pow(r,p*p)),q2=sub(pow(r2,p),pow(r2,p*p));
const R=[q1,q2,mul(q1,pow(r,p**3-2))].map(trCube);
const expected=R.map(t=>+(t===trCube(x0)));
const observed=[0,0,0];let x=x0;
const tr=([a,b,c])=>mod(3*a+b+3*c);
for(let i=0;i<L;i++){
const t=[tr(x),tr(mul(x,r)),tr(mul(x,r2))];
[[0,1],[0,2],[1,2]].forEach(([a,b],j)=>{if(!t[a]&&!t[b])observed[j]++});
x=mul(x,[0,1,0]);
}
if(expected.join()!==observed.join())throw Error(p);
out.push([p,tag===1,expected.join("")]);
}
return out;
};
console.log(replay());
```
