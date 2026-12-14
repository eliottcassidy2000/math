# All finite Frobenius lifts on the binary four-cycle

Extend the [first wild layer census](https://github.com/eliottcassidy2000/math/blob/5f0bba9dc1133e43b06d80dc804c34109c9caa24/research/rule90_first_wild_clock_exact_finite_lift_counts_20261214.md) to J⁴=1 over the binary coefficient ring. Count vectors U satisfying U(J)²=U(J²) mod 2^r, not just their seeds. At r=1 there are 16; at r=2 there are 32 over eight seeds. For r≥3 put A=floor((r+1)/4). The exact count is

`32 + 2^(r+1)(r−2A) + 1_(r≡3 mod 4 and r≥7)·2^(r+2).`

The only seeds at and above r=3 are zero and the four monomials, so mod 8 is the sharp all-seed stopping test on this clock. Finite vectors continue growing after the seeds stabilize. Per monomial seed, exactly two of its eight finite unit lifts can extend one digit (including the monomial), and only the monomial can extend two.

## Unit branch

Let U=a+bJ+cJ²+dJ³. A three-tap binary seed fails mod 4 because ab+cd is odd, so every unit seed passing mod 4 is a monomial; translate to 1. The odd equations force b,d≡0 mod 2^(r−1), since the matrix on b,d has odd determinant a²−c². The even equations then reduce to a²−a≡c−c² and 2ac≡b+d, modulo 2^r. The second forces c to be a multiple of 2^(r−2). For each of its four choices, the first determines exactly one odd a: a↦a²−a bijects the odd classes with the even ones, by factoring pairwise differences. There are two choices of b,d for the prescribed sum. To extend one digit both old b,d must vanish; this leaves c=0 or 2^(r−1), and both lift by taking the new high digits of b,d to meet the sum. To extend two digits the old c must vanish as well. Thus the unit count is 32 for every r≥3.

## Zero augmentation branch

The augmentation is idempotent and therefore zero in this branch. Write t=b+d, a+c=−t, x=a−c, y=b−d. The difference U²−U(J²) evaluates to 4t² at −1 and (x+iy)²+2t at i. The four-point inverse, including its denominator 4, makes coefficientwise vanishing mod 2^r equivalent to

`4t²≡0 (mod 2^(r+1)),   x²−y²+2t−2t²≡0 (mod 2^(r+1)),   xy≡t² (mod 2^r).`

For fixed t modulo 2^r, x,y range independently modulo 2^(r+1) with the parity of t (use x=2a+t, y=2b−t). Since r≥3 implies t even, set x=2X, y=2Y. Then t is uniquely determined by t−t²≡2(Y²−X²) mod 2^r in the even classes. Its truncated valuation is that of the right-hand side. The last equation reads XY≡t²/4 mod 2^(r−2).

When t²≡0 mod 2^r the remaining requirements are v₂(X),v₂(Y)≥A and v₂(XY)≥r−2. To see this, when r=2k the threshold on v₂(Y²−X²) is k−1, and when r=2k+1 it is k. For unequal coordinate valuations the square difference has valuation twice the smaller; for equal valuations the product condition already forces both sufficiently large. These give A=floor((r+1)/4). After dividing both coordinates by 2^A, count pairs modulo 2^(r−A) whose valuations sum to at least r−2−2A. If d=r−2−2A and m=r−A, then each first-coordinate valuation from 0 to d−1 contributes 2^(2m−d−1) and the tail contributes 2^(2m−d). This yields 2^(r+1)(r−2A).

The exceptional branch has r=2k+1 with v₂(t)=k. Here v₂(Y²−X²)=k−1 and v₂(XY)=2k−2. Equal coordinate valuations are impossible: both would be k−1, and the difference of two odd squares is divisible by 8. Unequal valuations force the pair ( (k−1)/2, 3(k−1)/2 ) in either order. This occurs exactly when k is odd and at least 3, and the last congruence is automatic (only one leading bit remains to be matched). Counting the two orders gives 2^(r+2). The resulting valuations in both branches imply X,Y even and t divisible by 4, so every coefficient in this branch is even. For sharpness, 1+2J+J² passes mod 4 with nonzero even-augmentation seed 1+J².

## Replay

~~~js

function grid(R){
 let L=Array.from({length:16},(_,v)=>[v&1,(v>>1)&1,(v>>2)&1,(v>>3)&1]), out=[];
 const seed=x=>x.reduce((y,z,i)=>y|((z&1)<<i),0);
 for(let r=1;r<=R;r++){
  const h=2**r,M=h*2,ct={},aug=[0,0];for(const x of L){const s=seed(x);ct[s]=(ct[s]||0)+1;aug[(x[0]+x[1]+x[2]+x[3])&1]++;}
  out.push({r,size:L.length,aug,ct});
  if(r===R)break;
  const Q=[];
  for(const x of L)for(let f=0;f<16;f++){
   const a=x[0]+((f&1)?h:0), b=x[1]+((f&2)?h:0),c=x[2]+((f&4)?h:0),d=x[3]+((f&8)?h:0);
   if((a*a+c*c+2*b*d-a-c)%M===0&&(2*(a*b+c*d))%M===0&&
   (b*b+d*d+2*a*c-b-d)%M===0&&(2*(a*d+b*c))%M===0)Q.push([a,b,c,d]);
  }L=Q;
 }return out;
}
for(const z of grid(10)){
 const {r,size,aug,ct}=z;
 if(r===1){if(size!==16)throw Error("mod 2");continue;}
 if(r===2){if(size!==32||Object.keys(ct).length!==8)throw Error("mod 4");continue;}
 const a=Math.floor((r+1)/4),extra=r>=7&&r%4===3?2**(r+2):0;
 if(aug[0]!==2**(r+1)*(r-2*a)+extra||aug[1]!==32||Object.keys(ct).length!==5)
  throw Error(JSON.stringify(z));
}
~~~

This is about the binary cyclic four-clock, not the Klein group, larger binary residue fields, or the actual prime wall.


## Sharp filtered stopping digit, not just the last bad seed

The [general filtered bound](https://github.com/eliottcassidy2000/math/blob/6ed1967d72910a2384b1cccccd87fc3b7663f2e5/research/rule90_terminal_conductor_boundary_every_prime_filtered_precision_20261214.md) gives 4e+2 comparison digits sufficient to force e zero coefficient digits on this clock. The valuation calculation above closes the exact threshold: **3** comparison digits for e=1, and **4e** for every e≥2.

For r≥3 let m=min(v₂(X),v₂(Y)). Both branches already give m≥1, and v₂(t/2)≥2m. Since the coefficients are X−t/2, Y+t/2, −X−t/2, and −Y+t/2, their common valuation is m (with valuations truncated at the modulus when necessary). In the ordinary branch the smallest m is A=floor((r+1)/4), attained by X=2^A, Y=0. In the exceptional branch at r=4l+3 with l≥1 it is l. Thus the minimum is 1 at r=3 and floor(r/4) at all r≥4.

For an explicit last failing vector at e≥2 set l=e−1, r=4l+3, X=2^l, Y=2^(3l), and let t be the unique even solution t−t²≡2(Y²−X²) mod 2^r. Its valuation is 2l+1. Then XY and t²/4 are both 2^(4l) mod 2^(4l+1). This witnesses every claimed threshold sharply. A simple calculation can produce t: start at 0 and iterate t←2(Y²−X²)+t² modulo 2^r; on even t each iteration gains a binary digit.

On the equally wide [Klein clock](https://github.com/eliottcassidy2000/math/blob/1a6de3316930fae477000e5c8a0077779e30f51a/research/rule90_elementary_four_eight_clock_exact_finite_census.md) the sharp comparison precision is instead **2e+1**. More generally for an elementary binary clock whose last primitive zero-augmentation solution occurs at precision R₀, it is 2(e−1)+R₀+1. There the address-squared map vanishes on the augmentation ideal, so dividing a solution of common coefficient valuation s by 2^s reduces its available precision by exactly 2s. Both the upper bound and sharp witness follow from the last primitive precision. In particular the elementary eight-clock uses **2e+2** at every e≥1, unlike the cyclic eight-clock's 12 digits already for one output digit.

~~~js
for(let e=2;e<=40;e++){
 const l=BigInt(e-1),r=4n*l+3n,M=1n<<r,mask=M-1n;
 const X=1n<<l,Y=1n<<(3n*l);
 let t=0n;
 for(let j=0n;j<=r;j++) t=(2n*(Y*Y-X*X)+t*t)&mask;
 const a=X-t/2n,b=Y+t/2n,c=-X-t/2n,d=-Y+t/2n;
 const E=[a*a+c*c+2n*b*d-a-c,2n*(a*b+c*d),b*b+d*d+2n*a*c-b-d,2n*(a*d+b*c)];
 if(E.some(v=>(v&mask)!==0n)||[a,b,c,d].every(v=>v%(1n<<BigInt(e))===0n))
  throw Error("filtered witness "+e);
}
~~~
