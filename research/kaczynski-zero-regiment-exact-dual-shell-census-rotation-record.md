# Exact same-shell Collatz census, paired sign height, and the rotation record

Extends Euler's [arbitrarily long actual same-shell ascent](https://github.com/eliottcassidy2000/math/commit/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177) and the [dual marked first-crossing construction](https://github.com/eliottcassidy2000/math/commit/a20d58060414f7fe446434721283eb7002af3835). Here the entire high-shell survivor set, not merely an existence example, has an exact formula.

Let alpha=log_2(3), S_i=floor(i alpha), Q_i=2^S_i, P_i=3^i, and a_i=S_i−S_(i−1). Set C_0=0, C_i=3C_(i−1)+Q_(i−1). For sign s=±1 the accelerated positive odd map is (3x+s)/2^v2(3x+s). The floor itinerary determines one plus residue r modulo M=2Q_N; the minus residue is M−r by negation. On those actual legal cylinders
    x_i=(P_i x+s C_i)/Q_i.
For i=1..N, write lambda_i=P_i/Q_i in (1,2), gamma_i=C_i/P_i in [0,i/3], and define the two exact phase margins
    eta_- = min_i (1−1/lambda_i),
    eta_+ = min_i (1−lambda_i/2).
No phase is exactly an endpoint by unique factorization.

## 1. Unique itinerary for every high-shell survivor

Fix absolute dyadic shell [B,2B), B=2^H, and consider an arbitrary positive odd seed x. A strict N-odd-step survivor means x<x_i<2B for each i≥1. If B>N/(3 min(eta_-,eta_+)), then every strict survivor on either sign MUST follow the floor itinerary a_1,..,a_N.

Proof. For its actual cumulative valuations T_i, actual endpoint multiplier equals
    x_i/x=(3^i/2^T_i) ∏_(j<i)(1+s/(3x_j)).
All prior x_j≥x≥B. On the plus rail, if T_i≤S_i−1, the multiplier is already >2 before the positive correction. If T_i≥S_i+1, its homogeneous multiplier ≤1−eta_+, and the correction product ≤exp(N/(3B))<exp(eta_+); their product <1. Both contradict survival. On the minus rail, T_i≥S_i+1 gives multiplier <1 automatically. If T_i≤S_i−1, the homogeneous multiplier ≥2/(1−eta_-), and the correction product ≥1−N/(3B)>1−eta_- by Bernoulli, giving >2. Thus T_i=S_i on both rails. Conversely the floor itinerary gives strict lower comparisons automatically on plus, and on minus because gamma_i≤N/3 and x>N/(3eta_-).

The upper comparisons on this unique cylinder have exactly one interval cut:
    U_s(B)=min_i (2B/lambda_i−s gamma_i).
The strict survivors are precisely the odd lattice points in [B,U_s(B)) congruent to r (plus) or M−r (minus), as long as the stated high-shell bound holds. Formula is entirely rational and uses exact integer inequalities.

Let L=2/max_i lambda_i. Then
    LB−N/3 ≤ U_+(B) ≤ LB ≤ U_-(B) ≤ LB+N/3.
For fixed N, as shell height tends to infinity, the proportion of positive odd shell seeds with strict N-step survival on either sign is EXACTLY
    D_N=(2/M)(L−1)=2^(−S_N)(2/max_i lambda_i−1).
Unlike an annealed survival density this describes actual consecutive accelerated trajectories. The exponent is −log(3): D_N=3^(−N+o(N)), as follows from the effective polynomial phase-margin estimate below. No claim about indefinite survival of any fixed seed is implied.

## 2. Paired signs, same physical shell, exact minimum lift

For H≥S_N+1 take the least legal representatives on both sides:
    x=B+r, y=B+M−r.
Their sum is 2B+M, so for every prefix
    x_i+y_i=lambda_i(2B+M)
exactly. The two upper comparisons and the minus lower comparison are equivalent to
    B > T_upper := max_i R_i max(r+gamma_i,M−r−gamma_i),
    B > T_lower := max_i (gamma_i/(1−1/lambda_i)−(M−r)),
where R_i=P_i/(2Q_i−P_i). The plus lower comparison is automatic. Thus the least shell height in this common lift frame is exactly the smallest H≥S_N+1 with 2^H>max(T_upper,T_lower). If the least representative on either rail fails an upper bound, no larger representative in that shell repairs it; the least minus representative may fail a lower bound while a larger one succeeds, which is why this is a theorem about the specified common lift, not a global minimum over all possible pairs.

For a count of larger complementary marks, in a shell satisfying the high-shell bound write x=B+r+uM, y=B+(M−r)+vM. The allowed u,v are integer intervals from zero through their exact upper endpoints. Prescribing the physical combined lift x+y=2B+(1+k)M forces u+v=k; the number of pairs is exactly the coefficient of z^k in (1+...+z^U)(1+...+z^V), with U,V the actual allowable upper indices. This is a triangular or trapezoidal convolution, not an independent choice of local chart.

## 3. The size estimate and exact rotation record controller

A standard consequence of the effective lower bound for linear forms in logarithms of fixed rational numbers (E. M. Matveev, [2000 paper](https://doi.org/10.1070/IM2000v064n06ABEH000314)) is that every nonzero a log3−b log2, with |a|,|b|≤O(N), has absolute value ≥c N^(−K) for effective fixed positive constants c,K. Therefore eta_±≥c' N^(−K), R_max≤C N^K. This uses only the real logarithms of 2 and 3, not any conjectural gap estimate.

For any N, the preceding elementary comparison constructs the paired shell as soon as B>(M+N)/min(eta_-,eta_+). Thus the common marked seed needs only
    H+1 = floor(N log2 3)+O(log N)
bits, improving the earlier elementary 2S+O(log N) upper estimate. This is an upper bound for the specified construction, not a lower bound for all possible same-shell orbits.

More strongly, let rho(N) be the unique index maximizing lambda_i, equivalently R_i. This is the one-sided upper approach record of i alpha mod 1. For all sufficiently large N it is EXACTLY the prefix controlling T_upper, not just an approximation.

Indeed P_i/P_j after division by the appropriate Q ratio gives an exponential of a nonzero linear form for i≠j. The same lower bound implies |lambda_i−lambda_j|≥c'' N^(−K), hence also |R_i−R_j|≥c''' N^(−K). Put A=max(r,M−r)≥M/2; then |max(r+gamma_i,M−r−gamma_i)−A|≤N/3. The winning record's advantage over any other i is at least
    (M/2)c''' N^(−K)−(2N/3)C N^K,
strictly positive eventually because M grows exponentially. The entire T_lower is O(N^(K+1)), negligible compared with M. Consequently for all sufficiently large N the *exact* least common lift height is controlled by just the marked rotation record rho(N). Its padding above the cylinder size satisfies
    H−(S_N+1) = log_2 R_rho + O(1),
since M R_rho/2 ≤ T_upper ≤(M+N/3)R_rho. Note the distinction between a common physical lift and allowing separate phase optimizers.

## 4. Exact computation

Using BigInts, all N=1..2048 were checked: the unique largest upper ratio occurred exactly at the rotation record, and the minus lower bound never exceeded it. Maximum observed padding H−(S_N+1) was 11, first at N=1676. Records through 2048:
    1,3,5,17,29,41,94,147,200,253,306,971,1636.
Selected pairs (N, S_N, H, controller):
    (41,64,71,41)
    (53,84,92,41)
    (144,228,236,94)
    (477,756,767,306)
    (1024,1623,1634,971)
    (2048,3246,3257,1636).
All six paired trajectories replayed at those exact common shell heights. At each odd rung both are strictly above their own seed and below 2B, on the real signed arithmetic maps. The observed record claim for every finite N is not asserted; the proof above gives eventual exactness.

Replay algorithm:
```js
let P=1n,Q=1n,C=0n,r=1n,z=1n,S=0,prev=[],rec=0,RP=0n,RQ=1n;
for(let n=1;n<=2048;n++){
 let p=3n*P,s=p.toString(2).length-1,a=s-S,k=-1n;
 for(let j=0n;j<(1n<<BigInt(a));j++)
   if((3n*(z+2n*P*j)+1n)%(1n<<BigInt(a+1))===(1n<<BigInt(a))){k=j;break}
 if(k<0n)throw Error("cylinder");
 r+=2n*Q*k;z=(3n*(z+2n*P*k)+1n)/(1n<<BigInt(a));
 C=3n*C+Q;Q=1n<<BigInt(s);P=p;S=s;let M=2n*Q;
 prev.push([P,Q,C]);if(P*RQ>RP*Q){RP=P;RQ=Q;rec=n}
 let num=0n,den=1n,ib=0,low=0n;
 for(let i=0;i<prev.length;i++){
   let [p,q,c]=prev[i],u=p*r+c,v=p*(M-r)-c,an=u>v?u:v,ad=2n*q-p;
   if(an*den>num*ad){num=an;den=ad;ib=i+1}
   let lo=c/(p-q)-(M-r);if(lo>low)low=lo
 }
 if(ib!==rec||low*den>num)throw Error("record");
 if([41,53,144,477,1024,2048].includes(n)){
  let B=1n<<BigInt((num/den).toString(2).length),x=B+r,y=B+M-r;
  let u=x,v=y;
  for(let j=0;j<n;j++){
   let d=prev[j][1]/(j?prev[j-1][1]:1n);
   let a1=3n*u+1n,a2=3n*v-1n;
   if(a1%d||a2%d||(a1/d)%2n!==1n||(a2/d)%2n!==1n)throw Error("valuation");
   u=a1/d;v=a2/d;if(u<=x||v<=y||u>=2n*B||v>=2n*B)throw Error("shell");
  }
 }
}
```

## Archive transfer
- [Common physical words near guard capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md): the two physical representatives are selected in the SAME shell and exact prefix cylinder; their valid interval cut is not an abstract intersection of unrelated phase windows.
- [Gauss radial pole window](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-radial-pole-window.md): radius is a layer, not a single angular state. Here a single extreme record controls the ray height even though every interior phase exists.
- [Height-volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md): count the full congruence slice before maximizing; yields actual limiting density and the exact marked pair convolution.
- [First shell primitive-prime inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/first-shell-prime-isolation/README.md): first excluded shell/record reveals a missing mark, yet exact lifting and stable recovery are distinct. This may inform a marked-height test for absolute shtuka and prime-array first exits, without transferring a Collatz existence claim to RH or Gilbreath.
