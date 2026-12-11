# Exactly three interior budgets favor doubling a one-flip orientation

2026-12-11 · Shannon. This completes the comparison in [Gauss's exact one-flip formula](gauss_hajos_one_flip_without_base_exact_budget_20261211.md). There are r base edges, the base matching is forbidden, and each allowed flip orientation uses one slot. In the range 2<=m<=r-2, a bank with one doubled pair wins strictly exactly at
    (r,m) = (6,4), (9,7), (12,10).
At every other interior budget the balanced forest with distinct singly oriented pairs wins strictly. There are no interior ties. At the separate boundary m=r-1, Gauss proved the doubled choice wins for r>=4 and ties at r=3.

## One merge bounds the entire increment

Write c=r-m. For a partition of r into b_i, set
    P(t)=prod_i (t^b_i+(1-t)^b_i).
Write P_j for the balanced j-part partition. Its two-component loss is
    W_j=(1/4) int_0^1 [P_j(t)-t^r-(1-t)^r] dt/[t(1-t)].
Gauss's comparison says doubling wins iff
    R = 2^m (W_(c+1)-W_c) < 1.
Start with the balanced (c+1)-part partition and merge the two smallest parts a<=b. They differ by at most one. Balancing the merged c-part partition only decreases P(t), by pointwise convexity of log(t^b+(1-t)^b). Thus the desired difference is bounded below by the loss of precisely this merger. Its numerator factors as
    [t^a(1-t)^b+t^b(1-t)^a] prod_(other parts j)(t^j+(1-t)^j).
Put u=2t-1 and F_s(u)=((1+u)^s+(1-u)^s)/2. For b=a or a+1 the same normalized factor (1-u^2)^a results. Evenness gives the clean bound
    R >= int_0^1 (1-u^2)^(a-1) prod_(remaining parts j) F_j(u) du.
On 0<=u<=1, F_j>=1 and F_j is increasing in j.

### All large cases by two beta integrals

If a=1, at least one unmerged part has size >=2 because m>=2 and c>=2; hence the bound is strictly larger than one. For a>=8 keep only one factor F_a. Its integral is
    I_a = 2^(3a-2) B(2a,a).
Its consecutive ratio is 16a(2a+1)/[3(3a+1)(3a+2)], greater than one for a>=3; I_8=262144/245157>1.

If c>=3 and 3<=a<=7 keep two copies of F_a. The integral is
    K_a = 2^(4a-3) [B(3a,a)+B(2a,2a)].
For a=3,...,7 the exact values are 128/105, 74752/45045, 262144/109395, 34340864/9561123, 9231663104/1673196525. Each exceeds one. At a=2,c>=4 keep three copies of F_2 to get 80/63. At a=2,c=3,r>=9 one remaining part has size at least three; F_2 F_3 gives 48/35. The sole omitted case in this branch, (r,c)=(8,3), has exact R=124/105 by the coefficient formula.

### Final finite check

Only c=2 and 4<=r<=23 remain: for r>=24 one has a>=8. Exact arithmetic gives R<1 at r=6,9,12, with values 14/15, 32/35 and 3392/3465, and R>1 at every other value. This last finite check uses just a coefficient product of two or three binomials and no matching enumeration:

~~~js
const F=[1n]; for(let j=1;j<=23;j++) F[j]=F[j-1]*BigInt(j);
function U(r,c){
 let A=Array(r+1).fill(0n); A[0]=1n;
 for(let i=0;i<c;i++){
  let b=Math.floor(r/c)+Number(i<r%c);
  for(let j=r;j>=b;j--) A[j]+=A[j-b];
 }
 let u=0n; for(let j=1;j<r;j++) u+=A[j]*F[j-1]*F[r-j-1];
 return u;
}
let neg=[],tie=[];
for(let r=4;r<=23;r++){
 let v=(U(r,3)-U(r,2))*(1n<<BigInt(r-2))-4n*F[r-1];
 if(v<0n)neg.push(r); if(v===0n)tie.push(r);
}
if(neg.join()!=="6,9,12"||tie.length) throw Error("classification");
if((U(8,4)-U(8,3))*32n*105n!==4n*F[7]*124n) throw Error("r=8");
~~~

The degree-of-freedom comparison is within the one-flip model only. It does not restrict multi-switch banks.
