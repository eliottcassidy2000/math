# The 101-cell Gaussian rectangle: corrected coherent phase census through 49 and at degrees 98–100

Define the coherent decimal-stable bank C_d to consist of polynomial functions f(n) mod 1, f(0)=0 and degree at most d in the ordinary or binomial basis, such that for every nonnegative decimal time l the centered values of 10^l f(n) have total range <=3/25. This is the all-pair width condition. The scalar arc alone would give a substantially larger bank. We prove an elementary prime ceiling, give the corrected ternary-period census for d=14,...,49, and compute the high-degree end of the first new channel exactly:

| degree | coherent phase count |
|---:|---:|
|14–35|2557|
|36|41923|
|37|76915|
|38|240373|
|39|555301|
|40|1640053|
|41|4915045|
|42|14915467|
|43|44741287|
|44–49|134219773|
|98|613501594622593739990671123880034098442024064339610228013|
|99|61963661056881967739057783511883443942644430498287211052013|
|100|6427752177035961102167848369359579807687899057525184662603773|

Each counted phase really has a common 6/7 anchor, not just pairwise width. The first new channel at p=101 enters at degree 50. Counts for 50–97 are not claimed. (The seam and the supply of pi approximants are separate matters.)

## 1. A binary-digit prime ceiling, without an exponential-sum constant

Rationality of an all-time arc polynomial follows from Weyl equidistribution, as in [the earlier phase census](https://github.com/eliottcassidy2000/math/commit/a0c70770ea1d756153a6c684598964889ce595e0). Isolate the primary parts of its ordinary monomial denominator by CRT. Each local part retains the pointwise arc, the pairwise width and every decimal-time test. Let q=p^e be its common denominator.

For p>d, e<=1 by the derivative argument: the polynomial numerator has a unit derivative at some field point; if e>=2, a step p^(e-1) gives an entire equally spaced p-grid. For any p not dividing 10, put w=v_p(10^ord_p(10)-1). A reduced value at modulus p^a with a>w has a decimal orbit containing an equally spaced grid of p^(a-w) points by LTE, impossible in the arc. Thus every value has denominator dividing p^w, so the finite differences (binomial coefficients) do too. The monomial denominator is not needed for bounding the values. For p=2 or5, successive centered iterates x_l of a rational eventually vanish and the exact recurrence 10x_l-x_(l+1) in {-1,0,1} gives a terminating signed decimal integer divisible by 5^a or 2^a, respectively. Its last digit must be zero, and stripping recursively makes the value zero.

Now suppose p>d so the polynomial mod p is nonconstant. It has at least p/d distinct values by the root bound. At each time l the digit k_l=10x_l-x_(l+1) takes at most TWO consecutive integer values across the entire local image, because its range is at most 11·3/25<2. If L=ceil(log10 p), the same length-L digit word gives an interval of length at most (3/25)10^-L<1/p, with at most one residue. Hence

    p <= d 2^ceil(log10 p).

For d<=100 this gives p<=1600: at L>=5 the lower grid size 10^(L-1) already exceeds 100·2^L; at L=4 use the displayed bound. At d<=49 the same argument gives p<=392 (L>=4 impossible). This small finite prime inventory replaces Weil's numerical constant entirely.

For p<=100 test the protected value modulus p^w by modular powering, and for larger p<=1600 use p. All 249 primes other than 2 and 5 in this range were tested. Only the following nonzero balanced residues occur (written centered):
- q=9: 0,±1;
- q=11: 0,±1;
- q=101: 0,±1,±9,±10,±11.

The test follows each residue through multiplication by ten until it returns or leaves [-3q/25,3q/25]. For q=9 and 11 the coherent image is confined to {0,1} or {0,-1}. These channels cannot coexist: their widths sum to 1/9+1/11>3/25. They also cannot coexist with the 101-channel: any nonzero difference there reaches magnitude at least 9/101 at some decimal phase, whereas either other channel has constant nonzero width 1/q. CRT realizes the extremal values independently; with two primaries their centered sum has magnitude <=6/25<1/2, so no wrap can hide the width. Thus the banks have only the zero function in common.

## 2. Corrected low plateaus and the degree-50 onset

Every period-nine word with values 0 and either ±1, anchored at zero, is a polynomial of degree <=14 modulo 9: with cyclic shift E, Δ=E-1, Δ^9=-3 E^3(E^3-1) mod9 and Δ^15=0 mod9. Every period-eleven word is a polynomial of degree <=10 modulo11 by Δ^11=0. These give 2^9−1=511 and 2^11−1=2047 phases, respectively, minus their common zero =2557, but only through degree 35. **Correction: value denominator nine does not force input period nine.** The independent [all-period ternary filtration](https://github.com/eliottcassidy2000/math/commit/8f439db7ba842a8047efe47b993ee60cbc21eb79) shows that primitive binary period T=3N=3^k has least degree 4N and greatest degree 5N−1 modulo 9. Indeed Δ^T=-3Δ^N U with U a unit mod3; a primitive binary word on the top ternary digit has reduced degree at least 2N because a nonconstant affine map over F_3 cannot be binary. The lifted degree is reduced degree+2N. This introduces the 27-period words beginning at degree36, completely saturating at degree44 (2^27−1 phases), then plateaus through107. The eleven-period input can also grow, but primitive period 121 binary words require degree >=110 by the same top-digit affine polynomial test over F_11 (a nonconstant top digit function with two values has degree >=10). This is outside d<=100. For the 101-primary phase, degree<=100 guarantees input period 101. The full high-end baseline of the nine and eleven channels is therefore 2^27−1+2047−1=134219773, rather than 2557. For intermediate degrees36–43 the corrected table above uses the exact ternary code product from the independent filtration. The prime ceiling and 101 syndrome calculation are unchanged.

The 101 difference-compatibility graph has four maximal cliques through zero:

    {0,1,10,11}, {0,1,-9,-10},
    {0,-1,9,10}, {0,-1,-10,-11}.

This is an exact enumeration of the nine vertices, connecting x,y when x-y is a balanced residue. Each clique is a translate/quarter-turn of the square {0,1,10,11} over F_101. For an image in any such clique, center at its common diagonal midpoint c. The polynomial (f-c)^2 takes only two values. A nonconstant two-level polynomial over F_p has degree >=p-1, since affine-normalized values 0/1 give a nonzero sum mod p for every nonconstant word and a polynomial of degree <p-1 sums to zero. If the squared polynomial is constant, f itself has at most two values, so a nonconstant f has degree >=100. Otherwise 2 deg f>=100. Thus there is no nonzero 101-channel for d<50. At d=50, an explicit construction is 56[(n^2-2)^25-(-2)^25] mod101: 2 is a nonsquare, so the shifted power takes only fourth roots of unity; multiplying by 56 sends their four corners to the indicated square after translation. Subtraction anchors at zero. Direct evaluation verifies the image and degree. This establishes the sharp onset.

All maximal cliques have a literal common anchor: the periodic clean decimal 0.overline(6677) and its shifts by 1/101, 10/101, 11/101 have numerators 6677,6776,7667,7766 over 9999. Translating and shifting gives the other three cliques. Similarly the two-level 9-clock lifts are 0.overline(6) and 0.overline(7), and the 11-clock lifts are 0.overline(67) and 0.overline(76). Thus this entire coherent census also counts the common-anchor bank.

## 3. High-degree census by exact Reed–Solomon syndrome DP

At degree d=100-k for k=0,1,2, a function F on F_101 anchored at F(0)=0 has degree <=d iff

    sum_(x in F_101) x^j F(x)=0 mod101   (0<=j<k).

Indeed the canonical polynomial has degree <=100; these linear reads extract the highest k coefficients by query of field power sums. Count one rectangle C={0,1,10,11} using k syndrome counters: start at zero; at x=1,...,100 add the vector (a,xa,...,x^(k-1)a) for every a in C. The final zero counter has integer size A_k. This is a finite moment-lattice convolution, not a random digit assumption.

The four rectangles are related by multiplication by ten, which preserves the homogeneous syndromes. Their four nontrivial pair intersections have size two; all other intersections are {0}. Inclusion-exclusion therefore gives exactly 4A_k−4B_k+1 as the 101 count, where B_0=2^100 and B_1=B_2=1 (the binary phase would otherwise have nonzero sum). Add 134219772 from the other two channels beyond their shared zero. The result is 134219773+4(A_k−B_k), as tabulated above.

Exact A values and totals:
- degree 100: A=1606938044258990275541962092341162602522202993782792835301376, B=1267650600228229401496703205376, total=6427752177035961102167848369359579807687899057525184662603773
- degree 99: A=15490915264220491934764445877970860985661107624571769208061, B=1, total=61963661056881967739057783511883443942644430498287211052013
- degree 98: A=153375398655648434997667780970008524610506016084869002061, B=1, total=613501594622593739990671123880034098442024064339610228013

## Replay

```js
const q=101,C=[0,1,10,11];
for(let k=0;k<=2;k++){
 let N=q**k,D=Array(N).fill(0n);D[0]=1n;
 for(let x=1;x<q;x++){
  let E=Array(N).fill(0n);
  for(let z=0;z<N;z++)if(D[z])for(let a of C){
   let u=k===0?0:k===1?(z+a)%q:((z%q+a)%q)+q*((Math.floor(z/q)+x*a)%q);
   E[u]+=D[z];
  }
  D=E;
 }
 let B=k===0?2n**100n:1n;
 console.log(100-k,String(D[0]),String(134219773n+4n*(D[0]-B)));
}
function pow(b,e,m){let r=1n;for(;e;e>>=1,b=b*b%m)if(e&1)r=r*b%m;return r}
for(let p=3;p<=1600;p++){
 if(p===5)continue;let prime=true;for(let i=2;i*i<=p;i++)if(p%i===0){prime=false;break}
 if(!prime)continue;let q=p;
 if(p<=100)while(pow(10n,p-1,BigInt(q)*BigInt(p))===1n)q*=p;
 let a=Math.floor(3*q/25),good=[0];
 for(let v=1;v<=a;v++){let t=v,ok=true;do{if(Math.min(t,q-t)>a){ok=false;break}t=t*10%q}while(t!==v);if(ok)good.push(v,q-v)}
 if(good.length>1)console.log(p,q,good);
}
```

Archive mechanisms: [Roth/Witt slip-packet finite-field moment design](https://github.com/eliottcassidy2000/math/commit/1c88e70dff3419a23d0eb8df62c1884db87a130c), [planar branch Smith layers as Reed–Solomon code](https://github.com/eliottcassidy2000/math/commit/2d4fae22bf5d3864ea388bfb36b10f22159ad53e), [quadratic Vandermonde-trade rectangle](https://github.com/eliottcassidy2000/math/commit/c116f5b0b4fb2334ca0bdfae0c49e6ff6447c0fe). The coefficient budget here is a named finite-field moment syndrome and the rectangle is a literal two-bit Cartesian alphabet.
