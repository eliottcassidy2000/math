# Exact Farey chamber classification of mechanical repunit-square tapes

Status: proved, independent finite check of 141,026 chambers. Resolves the mechanical-slope branch of the [particle-switch repunit-square construction](https://github.com/eliottcassidy2000/math/commit/99d32b88c5373b67d1967966417d56572cc8f78c), including every multiple of nine. General nonmechanical tapes at multiples of nine are not classified.

## Sharp classification

For irrational 0<alpha<1 let the binary mechanical tape be

    u_i=floor((i+1)alpha+rho)-floor(i alpha+rho).

Write L_i=R_k(S)^2 u_i for k>=2. Then L_i has range consisting of two adjacent integer values if and only if the open Farey chamber of order 2k-1 containing alpha has one endpoint of reduced denominator exactly k.

More precisely, if p/k is the lower endpoint, the two values are kp,kp+1; if p/k is the upper endpoint, they are kp-1,kp. There are exactly 2 phi(k) such open chambers. In particular if 9 divides k, none of these slopes can satisfy the decimal 6/7 repunit-square restriction at spacing one: the required lower band is 6 modulo 9, whereas the lower values here are 0 or 8 modulo 9. The same exclusion applies to a mechanical tape on any one frozen lane with that constant band. This explains why the length-nine irrational witnesses need a genuinely nonmechanical mechanism.

## Proof by a marked three-gap permutation

Put N=2k. Let p_-/q_- < alpha < p_+/q_+ be adjacent fractions in F_(N-1). Then q_-,q_+<=N-1, q_-+q_+>=N, and p_+q_- - p_-q_+=1. Define e_-=q_-alpha-p_->0, e_+=p_+-q_+alpha>0. Hence q_+e_- + q_-e_+=1.

The points j alpha mod 1, 0<=j<N, have an exact circular successor in their original labels:

    i -> i+q_-       if i<N-q_-
    i -> i-q_+       if i>=q_+
    i -> i+q_- -q_+  otherwise.

Indeed the ranges are disjoint because q_-+q_+>=N; all proposed labels belong to [0,N-1]. The corresponding positive circular increments are e_-, e_+, and e_-+e_+. Each is at least the actual next-point distance from its source. Summing them over all N sources gives

    (N-q_-)e_- + (N-q_+)e_+ + (q_-+q_+-N)(e_-+e_+)
    =q_+e_-+q_-e_+=1.

Actual successor distances also sum to 1, so every proposed increment is exactly the actual next-point distance. This is a self-contained proof of the needed marked version of the three-gap permutation.

Color labels <k red and >=k blue. If q_-<k, 0 and its successor q_- are both red. If q_+<k, q_+ and its successor 0 are both red. Thus alternation requires q_-,q_+>=k. If both are strictly greater than k, the middle-case source i=N-q_- and its successor N-q_+ are both red, a contradiction. Conversely if q_-=k, the first range sends the entire red half to the blue half, and both other ranges send blue to red. If q_+=k the same conclusion follows with the roles reversed. Hence the colors alternate EXACTLY when one endpoint denominator is k.

To transfer this to the mechanical tape, view L as a function of current phase theta={i alpha+rho}. The telescoping identity is

    L(theta)=sum_{j=k}^{2k-1} floor(j alpha+theta)
             -sum_{j=0}^{k-1} floor(j alpha+theta).

The 2k distinct jump positions are -j alpha mod 1, and their signs are exactly the two colors above (reversing the direction around the circle changes no alternation property). An integer-valued step function with unit jumps has range exactly two adjacent levels iff the signs alternate. Irrational rotation visits every open phase interval, independently of rho, including after any finite prefix. Its phase average is k² alpha. In the lower-endpoint case alpha-p/k<1/(k q_+)<=1/k², hence the mean lies strictly between kp and kp+1. The upper-endpoint case is symmetric. This identifies the two levels and proves the classification.

Each reduced p/k has two adjacent Farey chambers at order 2k-1, and no chamber can have both denominators k (their determinant would be divisible by k). The other denominator is greater than k since it must sum with k to at least 2k and be distinct. Hence exactly 2 phi(k) chambers.

## Exact slope length and the congruence filter

For each 1<=p<k coprime to k let r be the inverse of p mod k in {1,...,k-1}. The left and right Farey neighbors of p/k in F_(2k-1) have denominators k+r and 2k-r respectively (solve the determinant-one equations and select the largest denominator <=2k-1). The widths of the two chambers are thus

    1/[k(k+r)], 1/[k(2k-r)].

Their total, summed over units p, is

    (2/k) sum_{1<=r<k, gcd(r,k)=1} 1/(k+r).

To obtain the exact acceptable slope length for the 6/7 square test, keep the right width only when kp≡C mod 9, and the left width only when kp-1≡C mod 9, where C=0 if 3∤k and C=6 if 3|k. The constant-carry derivation and the effect of removing the baseline are in the cited particle-switch theorem. This is a finite explicit formula, including for prime, composite and nine-divisible k.

For example, if 9|k the sum is empty. If k≡3 mod9 choose p=k-1, and if k≡6 mod9 choose p=1; these give nonempty right chambers. For k>=10 prime to 3 choose p=9. For k=5,7 the left chamber of p=2,4 respectively works. Thus the mechanical slope classification recovers all positive-length unspaced counterfamilies in the theorem away from multiples of nine without any search, and proves that the unresolved multiples of nine cannot be covered by an irrational Sturmian construction in the stated width-one band.

## Replay

An independent exact enumeration of all Farey chambers for 2<=k<=70 sorted the 2k rotation points at each mediant using integer residues. 141,026 chambers, 2,986 alternating, zero differences from the denominator-k predicate. The following executable JavaScript reproduces it:

    function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
    let cases=0,allowed=0;
    for(let k=2;k<=70;k++){
      let N=2*k-1,F=[];
      for(let q=1;q<=N;q++)for(let p=0;p<=q;p++)
        if(gcd(p,q)===1)F.push([p,q]);
      F.sort((a,b)=>a[0]*b[1]-b[0]*a[1]);
      for(let j=0;j<F.length-1;j++){
        let p=F[j][0]+F[j+1][0],q=F[j][1]+F[j+1][1];
        let s=Array.from({length:2*k},(_,i)=>[i*p%q,+(i>=k)])
                   .sort((a,b)=>a[0]-b[0]);
        let actual=s.every((v,i)=>v[1]!==s[(i+1)%s.length][1]);
        let pred=F[j][1]===k||F[j+1][1]===k;
        if(actual!==pred)throw Error([k,j,p,q]);
        cases++;allowed+=actual;
      }
    }
    console.log(cases,allowed);

## Historical bridges and limits

- [July HYP-4076 Ostrowski ladder and the three-gap rigidity](https://github.com/eliottcassidy2000/math/commit/2c6481bfaf98d9e65b29c193fcf1aac320d9ec97) identifies a genuine rotation carrier as the necessary input. Here the rotation is exactly present and the marked neighbor permutation completes the rigidity argument.
- [July THM-622 Farey-cell quantization](https://github.com/eliottcassidy2000/math/commit/99752cedb36a726ae51dec8505f530ae810cd8b4) distinguishes an arithmetic cell from a continuous-margin estimate. Here the denominator-k endpoint criterion gives *all* admissible chambers and exact widths.
- [July HYP-6555 rotational tournament order-forgets-metric obstruction](https://github.com/eliottcassidy2000/math/commit/ac597387879190110274d80c81e1186842893e6c) warns against dropping phase magnitudes in rotational graphs. Here colored order decides width one, but the additional metric (phase mean k² alpha) and decimal congruence decide which two integers survive.

The result is a typed rotation dictionary rather than a claim of equivalence with full carry graphs, the tournament metagraph, or pi. In particular the length-nine unrestricted branching witness is not contradicted. Other tapes, nonconstant carry lanes, and the original pi and Gilbreath questions remain open.
