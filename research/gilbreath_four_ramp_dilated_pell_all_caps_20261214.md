# Dilating the middle valley gives four near-maximal ramps at every large cap

[Gauss's four equal ramps](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md) attain the geometric ceiling 2B−4 along a Pell subsequence, at fixed bottom height 1. Allowing the **middle valley** to move while keeping the two outside endpoints at height 1 gives, for every sufficiently large even full-gap cap B, an all-prime admissible word with **at least 2B−O(sqrt(B)) cold comparisons before a jump of half-height 4**. Thus the optimal four-ramp coefficient is 2 at every large cap, not just on a subsequence. The square-root error is worst-case sharp for the scaled Pell subfamily below, not necessarily for the set of all four-ramp words. These are admissible words, not proved occurrences among consecutive primes.

## The movable valley and its marked norm

Take positive integers a>v and a≥5. In half-gap units use
```
1,...,a ; a−1,...,v ; v+1,...,a ; a−1,...,1 ; 5.
```
This has 4a−2v−2 unit jumps, followed by the first jump of half-height 4. Its full-gap cap is 2a. In the four complete-square images of the integer label offsets, multiply coordinates by 4 and keep signs +,−,+,−. Their centers are
```
A = −1
D = 8a²+1
C = 8a²−8v²−1
E = 16a²−8v²+1.
```
The ascending endpoint at half-gap j has offset 4x=center+(2j+1)²; the descending endpoint has 4x=center−(2j−1)². At a peak the next center moves up by 8a²+2, and at the valley it moves down by 8v²+2. This gives the displayed centers by induction from A. The final label has 4x=E+39.

Require the **integral** mark 2a²−v²=w². The four opposite-sign center differences are then 2(4a²+1), 2(4a²+1), 2(4v²+1), 2(4w²+1), up to signs. For primes congruent to 3 mod 4 none vanishes, since −1 is not a square. At a prime congruent to 1 mod 4, any coincident centers have agreeing character demands. Thus we can discard duplicate demands safely. This is the same marked norm at every wheel prime; no independent local choice of w is needed.

For p≥197, with four distinct centers the product of four nonresidue indicators gives at least (p−39−10sqrt(p))/16>1 simultaneous holes. Singles vanish, the six pair sums have magnitude 1, the four cubic terms have magnitude ≤2sqrt(p), and the quartic has magnitude at most 2sqrt(p)+1 by [Hasse's elliptic-function-field bound](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/). This last inequality accounts for two points at infinity for the square leading coefficient; the zero-center exclusions cost at most 2 before the final point. With fewer distinct centers use the one-, two-, or three-center estimate exactly as in Gauss's proof. One removed hole for the final endpoint therefore cannot fill the wheel. It suffices to use complete square images, even when a long prime exceeds the actual count of points in a ramp.

## All caps rather than a Pell subsequence

Let M be the product of odd primes ≤193, and choose the positive subsequence
```
w_j+c_j sqrt(2) = (1+sqrt(2))(3+2sqrt(2))^(Tj),  j=0,1,...
```
where T is any common multiple of the orders modulo those primes of the matrix [[3,4],[2,3]]. For an entirely explicit choice, use the lcm of the orders of GL(2,F_p), i.e. lcm(p(p−1)²(p+1)). Then c_j≡w_j≡1 mod M, w_j²−2c_j²=−1, and consecutive c_j have bounded ratio (a fixed constant, possibly very large).

For X=B/2 choose the largest c_j≤sqrt(X). Pick t≡1 mod M largest with t≤X/c_j, and put
```
a=t c_j,  v=t,  w=t w_j.
```
These satisfy the required norm and a≡v≡w≡1 mod M. Thus for p≤193 the centers collapse to the two seed centers exactly as in Gauss’s small-prime replay, with final offset 12 before scaling by 4. The explicit check below tests all 43 odd seed wheels; 2 is automatic. Also c_j is comparable to sqrt(X), so X−a<Mc_j=O(sqrt(X)) and v≤X/c_j=O(sqrt(X)). Thus
```
4a−2v−2 = 2B − [4(X−a)+2v+2] = 2B−O(sqrt(B)).
```
The outside endpoints remain at 1 throughout. Scaling all four ramps instead of the two interior amplitudes would not give this conclusion.

## The rate is sharp within this parametrization

Allow every c from the full sequence (1+sqrt(2))(3+2sqrt(2))^j and every positive t, even dropping the small-prime restrictions. To have deficit 4(X−ct)+2t+2≤d with X∈[N,2N] requires t≤d/2 and c≳N/d (for d≤N). The number of pairs (c,t) with these properties is bounded by the geometric tail sum of 2N/c over c≳N/d, hence O(d). Each pair covers O(d) integer values of X. Thus only O(d²) caps in the dyadic band can have deficit at most d. For a sufficiently small absolute constant times sqrt(N), some cap in each band remains out of reach. The cap-selection scheme therefore has the correct worst-case order of the error **within this scaled Pell family**. This counting argument is not a lower bound for all marks 2a²−v²=w² with arbitrary endpoints or for all admissible words.

For a concrete check bypassing the huge common-return constant: (a,v,w)=(13891,479,19639) gives cap 27782 and cold length 54604; (17576,104,24856) gives cap 35152 and length 70094. These individual choices pass the same exact small wheel, then the Hasse argument handles the other primes. The CRT composite-insertion argument could turn each admissible word into a conditional consecutive-prime instance under Dickson; the proof here does not establish Dickson.

## Replay
```js
// Exact checks for the dilated four-ramp Pell template.
const P=[];
for(let p=3;p<=193;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const mod=(x,p)=>(x%p+p)%p;
function centers(a,v){return [-1,8*a*a+1,8*a*a-8*v*v-1,16*a*a-8*v*v+1]}
function wheel(p,a,v){
 const C=centers(a%p,v%p), X=new Set([mod(C[3]+39,p)]);
 for(let z=0;2*z<p;z++)for(let j=0;j<4;j++)X.add(mod(C[j]+(j%2?-z*z:z*z),p));
 return X.size<p;
}
function check(a,v,c,w){
 if(c*c*2-w*w!==1||a!==c*v)throw Error("Pell parameters");
 if(P.some(p=>!wheel(p,a,v)))throw Error("wheel");
 const H=[...Array.from({length:a},(_,j)=>j+1),...Array.from({length:a-v},(_,j)=>a-1-j),...Array.from({length:a-v},(_,j)=>v+1+j),...Array.from({length:a-1},(_,j)=>a-1-j),5];
 const C=centers(a,v), phase=[a,2*a-v,3*a-2*v,H.length-1];
 let x=0,d=0;
 for(let i=0;i<H.length-1;i++){
  if(i&&Math.abs(H[i]-H[i-1])!==1)throw Error("cold comparison");
  x+=2*H[i];if(i>=phase[d])d++;
  const j=H[i], got=C[d]+(d%2?-((2*j-1)**2):(2*j+1)**2);
  if(got!==4*x)throw Error("center chart");
 }
 if(4*(x+2*H.at(-1))!==C[3]+39||H.length-2!==4*a-2*v-2)throw Error("last offset/count");
 if(Math.abs(H.at(-1)-H.at(-2))!==4)throw Error("first hot height");
 return {a,v,c,w,B:2*a,cold:H.length-2};
}
if(P.length!==43||P.some(p=>!wheel(p,1,1)))throw Error("seed");
console.log(check(29*479,479,29,41),check(169*104,104,169,239),check(5741,1,5741,8119));
```
