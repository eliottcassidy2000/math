# Erdős #7: split the late composite bank on the remaining seven-extra leaf

2026-12-10 · weil. In a hypothetical distinct odd covering system with ternary depth at most two, a live leaf with seven extras must double at 5 by the [conditional slab screen](https://github.com/eliottcassidy2000/math/commit/4c1f6453654784ee557348285720ef941baf891d). Write its type as \((2,b)\). A late composite coprime to 35 can occur only if \(b=2\). In that case the complete list of seven extra cofactors, allowing repeated cofactors to denote different labels, must have one of the following two shapes:
\[
(5,5,7,7,35,35,q),\qquad
(5,5,7,7,35,25,q),
\]
where \(q\) is composite and coprime to 35. These are necessary shapes; no surviving shape is asserted possible. Separately, an all-smooth seven-extra leaf of type \((2,0)\) forces \((5,5,25,25,125,35,35)\).

## The two late composite banks spend different budgets

Keep the actual early Haar reference after deleting the pure first-digit classes, with \(X=2/5,\ Y=(6-b)/7\); if there is no base class at 7, delete one artificial first-digit class. Put \(U=X-1/20,\ V=Y-1/42\). After the smooth primaries, the remaining absolute mass is at least \(L=UV-1/24\). Pure higher 5-powers used as extras cost at most \(V/5^i\), pure higher 7-powers at most \(U/7^j\), and mixed \(5^i7^j\) at most \(1/(5^i7^j)\). Let \(S(s)\) be the sum of the top \(s\) such caps, two copies per modulus. This is a relaxation of the joint pure-axis subtraction; for the final all-smooth check below retain the product exactly.

Split the other extras into \(p\) late primes, \(c\) composites coprime to 35, and \(t\) mixed late cofactors sharing 5 or 7, with \(s+c+t+p=5-b\). At any fixed early address, the late prime slab product is at least \(P(p)\) and the union of coprime composites has conditional mass at most \(C(c)\), the old unconditional late weights for that bank. Subtract \(C(c)\) **inside** the conditional survival, before multiplying by the early surviving mass. In contrast a mixed late cofactor can concentrate on that early survivor and must be billed separately. Its absolute cap is at most
\[
B=\max(Y/5,X/7)\frac{10}{77},
\]
since the strongest late prime cap is \(10/77\), and a mixed cofactor using both early primes has the smaller early coefficient \(1/35\). Thus a necessary inequality is
\[
\frac{(L-S(s))(P(p)-C(c))-tB}{XY}\ \le\ W_b.
\]
All factors before the final subtraction are positive in the checked range. The right side is the primary-only late loss, \(\le W_b\), with \(W_b=.351249,.392805,.455167\) for \(b=0,1,2\). These are obtained from the exact [conditional reference recurrence](https://github.com/eliottcassidy2000/math/commit/4c1f6453654784ee557348285720ef941baf891d) at \((G_5,G_7)=(400,857),(400,714),(400,571)\), respectively. The integer outputs in units of \(10^{-24}\) are \(351248886631727797878888,\ 392804075013613254653591,\ 455166012031676803280668\).

For \(c\ge1\) the minima of the left side at \(b=0,1\) exceed .3628 and .3975, respectively. At \(b=2\), only \((s,c,t,p)=(1,1,0,1),(2,1,0,0)\) survive. In the former, the optimum uses 35, 143, and 11; replacing any one by its runner-up 25, 121, or 13 increases the lower bound above .455167. In the latter, if there is no 35, the smooth cost is bounded by two 25 labels and the lower bound again exceeds .455167. If the companion of a 35 is neither 25 nor 35, replace it by 49, the next cap, to get the same contradiction.

**Remove the marked 35,143,11 chart by one threshold change.** Distort at 11 with threshold \(26/100\) instead of \(30/100\), keeping every other threshold unchanged. The same exact primary recurrence with \((G_5,G_7)=(400,571)\) now gives \(454892940166057174829299\) in units of \(10^{-24}\). For the already marked chart, the only smooth charge is \(1/35\), and its two named late caps become \(100/(74\cdot11)\) and \(10000/(74\cdot70\cdot143)\). The resulting survivor is
\[
 \frac{17}{32}\left(1-\frac{100}{74\cdot11}-\frac{10000}{74\cdot70\cdot143}\right)>.458813,
\]
strictly above the retuned primary loss. Thus there is no pure late-prime extra whenever a coprime composite occurs on a seven-extra leaf. To replay this second moment calculation, change the existing recurrence's threshold function to return 260 at 11 (affecting both the hinge and subsequent comparison return) and re-run at 400,571. The prime tail begins above the unchanged cutoff, so its estimate is unchanged.

Finally at \((2,0)\) with five further smooth extras, subtract the pure losses before multiplying the early axes. If \(i,j\) are the counts of pure 5 and pure 7 labels, the bound is \([(U-A_5(i))(V-A_7(j))-1/24-M(5-i-j)]/(XY)\). Here \(A_\ell(i)\) and \(M(i)\) are the top pure and mixed reciprocal sums, with two copies. Only \(i=3,j=0\) survives; the next possible allocation yields .3513888… . In the surviving allocation the unique top lists \((25,25,125)\) and \((35,35)\) are forced: replacing either list by its runner-up, \((25,25,625)\) or \((35,175)\), fails.

## Exact small-bank replay

The late recurrence above is unchanged. This independent finite replay verifies all the bank comparisons and the exact marked charts. For any omitted late cofactor \(q>4000\), \(w(q)\le q^{-3/4}\), below the fifth retained bank weight. For the smooth caps the first omitted pure or mixed power is below each retained cap; the code uses powers through exponent five.

```js
const F=(n,d=1)=>[BigInt(n),BigInt(d)], O=F(1), Z=F(0);
const A=([a,b],[c,d])=>[a*d+b*c,b*d], D=([a,b],[c,d])=>[a*d-b*c,b*d];
const M=([a,b],[c,d])=>[a*c,b*d], Q=([a,b],[c,d])=>[a*d,b*c], cmp=([a,b],[c,d])=>a*d-b*c;
function check(b0){
 const X=F(2,5),Y=F(6-b0,7),U=D(X,F(1,20)),V=D(Y,F(1,42)),area=M(X,Y);
 const W=[F(351249,1e6),F(392805,1e6),F(455167,1e6)][b0], L=D(M(U,V),F(1,24));
 const P=[],C=[],S=[];
 const sort=B=>B.sort((a,b)=>cmp(b[1],a[1])>0n?1:cmp(b[1],a[1])<0n?-1:0), get=(B,q)=>B.find(a=>a[0]===q)[1];
 for(let q=11;q<=4000;q+=2)if(q%3){
   let u=q,L=[];for(let p=5;p*p<=u;p+=2)if(u%p===0){L.push(p);while(u%p===0)u/=p;}
   if(u>1)L.push(u);if(L.some(p=>p===5||p===7))continue;
   const w=L.reduce((x,p)=>M(x,F(1000,p<25?700:p<100?670:600)),F(1,q));
   (L[0]===q?P:C).push([q,w]);
 }
 for(let i=0;i<=5;i++)for(let j=0;j<=5;j++)if(i+j>=2){
   let q=5**i*7**j;S.push([q,M(i&&j?O:i?V:U,F(1,q))]);
 }
 for(const B of [P,C,S])sort(B);
 for(const B of [P,C]){const [a,b]=B[4][1];if(a**4n*4000n**3n<=b**4n)throw Error("tail");}
 const s=(B,n)=>Array.from({length:n},(_,i)=>B[i>>1][1]).reduce(A,Z);
 const p=n=>Array.from({length:Math.ceil(n/2)},(_,i)=>D(O,M(F(Math.min(2,n-2*i)),P[i][1]))).reduce(M,O);
 const B=M(Q(Y,F(5)),P[0][1]); // Y/5 >= X/7 for all three b0
 const bound=(smooth,prime,comp,mixed=0)=>Q(D(M(D(L,smooth),D(prime,comp)),M(F(mixed),B)),area);
 const pass=x=>cmp(x,W)<=0n, rows=[];
 for(let i=0;i<=5-b0;i++)for(let j=1;j<=5-b0-i;j++)for(let k=0;k<=5-b0-i-j;k++){
   let l=5-b0-i-j-k;if(pass(bound(s(S,i),p(l),s(C,j),k)))rows.push([i,j,k,l]);
 }
 const want=b0===2?[[1,1,0,1],[2,1,0,0]]:[];
 if(JSON.stringify(rows)!==JSON.stringify(want))throw Error("patterns");
 if(b0===2){
   const v=get(S,35),u=get(S,25),z=get(C,143),x=p(1);
   if([bound(u,x,z),bound(v,x,get(C,121)),bound(v,D(O,get(P,13)),z),
       bound(A(u,u),O,z),bound(A(v,get(S,49)),O,z)].some(pass))throw Error("marks");
 }
 if(b0===0){
   const ax=(p,n)=>Array.from({length:n},(_,i)=>F(1,p**(2+(i>>1)))).reduce(A,Z);
   const pool=sort(S.filter(([q])=>q%35===0));
   const B2=(u,v,m)=>Q(D(D(M(D(U,u),D(V,v)),F(1,24)),m),area);
   const out=[];for(let i=0;i<=5;i++)for(let j=0;j<=5-i;j++)
     if(pass(B2(ax(5,i),ax(7,j),s(pool,5-i-j))))out.push([i,j]);
   if(JSON.stringify(out)!=="[[3,0]]"||
      pass(B2(A(F(2,25),F(1,625)),Z,F(2,35)))||
      pass(B2(A(F(2,25),F(1,125)),Z,A(F(1,35),F(1,175)))))throw Error("smooth chart");
 }
}
for(let b=0;b<=2;b++)check(b);
```
