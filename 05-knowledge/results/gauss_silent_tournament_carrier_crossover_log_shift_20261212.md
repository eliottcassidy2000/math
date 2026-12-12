# Silent tournament edits have a logarithmically shifted crossover

December 12, 2026. [Hadamard](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) and [Euler](https://github.com/eliottcassidy2000/math/commit/7c65b609a5d3be3a12924c48851d9bb7e8ed6273) identified the linear rate transitions. The equal-rate density is not where an observed silent mask has even odds of its two carriers. The four-vertex carrier has a label-count advantage and wins already O(log n) earlier. Here is the exact conditional mix.

## The two lattice windows

Let k count reversed arcs in a fair labeled n-vertex tournament, and call a nonempty flip mask silent if the resulting tournament is isomorphic to the original. For odd k consider alpha=k/n in a compact subinterval of (1,2); for even k use (3/2,2).

For one row in the following list let the mass be the multiplicity times the coefficient [u^j] F(u)^N. There are two masses A (smaller support) and B (larger support) in each parity:

| k parity | carrier | multiplicity | F(u) | N | j |
|---|---|---:|---|---:|---:|
| odd | transposition | binom(n,2) | (1+u)/2 | n−2 | (k−1)/2 |
| odd | inverse pair of 4-cycles | 3 binom(n,4) | (1+6u+u²)/8 | n−3 | (k−1)/2 |
| even | inverse pair of 3-cycles | binom(n,3) | (1+3u)/4 | n−2 | k/2 |
| even | double transposition | 3 binom(n,4) | (1+u)/2 | 2n−6 | k/2−1 |

Then P(at least one silent mask)=(A+B)(1+O(e^(−c n))) for some c>0 uniform on the stated compact intervals. Conditioned on this event, one carrier (counting inverse pairs only once) accounts for all k-masks except with exponentially small probability. Its large-support probability is B/(A+B)+O(e^(−c n)). In the odd case the small carrier gives one mask and the large gives two; in the even case that assignment is reversed.

Write alpha_* for Hadamard's respective equal-rate density. For a uniform bounded-lattice window put
```
 odd:  delta = k − 1.492261210277... n + (2/g_o) log n
       g_o = 1.030213969927..., C_o = 3.805478934377...
 even: delta = k − 1.684323594802... n + (1/g_e) log n
       g_e = 0.447063582062..., C_e = 1.721666632273...
```
(The definitions below, not the decimal truncations, define the center.) The large-carrier probability is
```
        C exp(g delta)/(1+C exp(g delta)) + o(1).
```
The 50/50 centers before rounding to the parity lattice are alpha_* n − 1.941344282239... log n − 1.297246875066... for odd, and alpha_* n − 2.236818296375... log n − 1.215247261743... for even, to o(1). At the unshifted equal-rate density with bounded integer rounding, the four-vertex carrier wins with probability tending to one.

## Exact point masses

For one fixed permutation, on each orbit of unordered comparisons the changed-edge bits are fair conditioned on their orbit parity (the sign from relabeling); different orbits use disjoint input bits. An outside vertex has an even change count on each moved vertex cycle. The transposition has one compulsory internal flip. In a 4-cycle the two diagonals make one odd orbit with exactly one flip and the four sides make one even orbit with the same law as a four-place outside row. In a 3-cycle the three internal arcs give one more even orbit. A double transposition has two compulsory flips, and its four cross-pairs form two independent even length-two orbits. This proves the displayed powers, including the internal O(1) shifts needed for the constants. A 4-cycle and its inverse cannot give the same mask because then their square would be a nontrivial involutive automorphism; such an automorphism would reverse a pair. For a 3-cycle equality with its inverse would force zero change.

## Control simultaneous and nonleading carriers

For bounded support, all but the two displayed types in each parity are exponentially smaller than the four-vertex contribution, by its lower-tail tilt. Here are the comparisons. With flip marker z in (0,1), write P_l=((1+z)/2)^l+((1−z)/2)^l for one exterior row along an l-cycle; P_l decreases with l. In odd parity, apart from the transposition and 4-cycle, the row polynomial is strictly below P_4, since even cycles of length at least six or extra moved cycles only decrease it and P_4−P_2 P_3=z²(1−z²)/4>0. In even parity, P_2² exceeds P_5 by (1−z²)(3+z²)/16 and exceeds P_3². Extra cycles again decrease the row factor. Unbounded supports are negligible uniformly: s moved vertices touch at least s(2n−s−2)/2 comparisons in nonsingleton orbits, each orbit of length l has its biased generating polynomial at most P_2^(l/2), and there are at most n^s permutations. At the fixed compactly bounded tilt this sum for s above any sufficiently large constant is at most exp(−c_1 s n) summed over s, even after multiplying by z^(−k). A local limit theorem gives the four-vertex exact point mass within a polynomial factor of its tilted generating function, so the strict exponential gaps survive.

For two distinct candidates omit their union from outside rows. Rows are then independent under the first candidate's exponential tilt, and their total required edit count differs from k by O(1). For two distinct transpositions, the second row has mean 1, strictly below alpha in the odd strip. For two distinct triples the second mean is 3/2 if they share at most one vertex; if they share two, its nonunanimous probability is 1/2+p/3 where p=alpha/2+O(1/n)>3/4 is the first triple's tilted probability. Both are strictly below the required alpha/2 probability in the relevant comparison (for 3/2 compare flip counts). For two distinct double transpositions under the first carrier's lower-tail tilt, a shared matched pair has mismatch probability p=alpha/4+O(1/n)<1/2, and every nonshared pair has probability 1/2. At most one pair is shared, so the second count has mean strictly above alpha. For two distinct unoriented 4-cycles, under the first cycle's tilt z<1, a side has disagreement probability (3z²+z⁴)/(1+6z²+z⁴)<1/2; a diagonal has probability 4z²/(1+6z²+z⁴), strictly larger than a side. New-vertex edges have probability 1/2. Every distinct cycle replaces a side by a diagonal or new-vertex edge, so the second mean is strictly above alpha. In mixed pairs, tilt the small carrier: a pair outside its internal support disagrees with probability 1/2; an internal pair has probability >1/2 after the small carrier's upper-tail tilt. In both parities the second carrier thus has mean at least 2>alpha. All strict gaps are uniform on the indicated compact intervals.

A Chernoff bound under the first tilt makes each double hit exponentially rare there. Undoing that tilt on the first exact event only divides the relative estimate by a point probability of order n^(−1/2). There are polynomially many pairs of bounded-support carriers, so the total overlap is exponentially small relative to A+B. This justifies the two-term probability and the conditional mask counts, including at the crossover.

## Constants and lattice correction

Write N=c n+b, j=alpha n/2+f, and theta>0 for the tilted point at mean alpha/(2c) in the F-law. Let v be that tilted variance and
```
 I = (alpha/2) log(theta) − c log F(theta),
 K = F(theta)^b theta^(−f) / sqrt(2 pi c v).
```
The lattice local limit theorem applied to the integer-valued j gives the coefficient (K+o(1)) n^(−1/2) exp(−nI), uniformly on the compact strip. This follows directly by Fourier inversion of the tilted span-one law, using its quadratic expansion near frequency zero and the strict modulus gap away from zero; the O(1) centering error from b,f does not change the leading Gaussian density. The log-rate derivative is (log theta)/2 by the saddle equation. Thus g=(log(theta_A/theta_B))/2>0 at alpha_*, and if h=2 for odd and h=1 for even,
```
 B/A = (C+o(1)) n^h exp(n(I_A−I_B)),
 C = (1/4 for odd, 3/4 for even) times K_B/K_A at alpha_*.
```
Taylor expansion on an O(log n)/n density window gives B/A=(C+o(1)) exp(g delta), with delta=k−alpha_* n+(h/g)log n. This proves the lattice law, retaining the parity rather than averaging it away.

## Replay

135,424 literal relabeling checks on n=4,5,6 recover all four exact single-carrier histograms. Scalar bisection prints the analytic crossover constants.

```js
function histogram(n,permutation){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const ix=new Map(E.map((e,i)=>[e.join(),i]));
 const a=E.map(([i,j])=>{
  const u=permutation[i],v=permutation[j];
  return [ix.get((u<v?[u,v]:[v,u]).join()), +(u>v)];
 });
 const h=Array(E.length+1).fill(0);
 for(let w=0;w<1<<E.length;w++){
  let k=0;
  for(let i=0;i<E.length;i++)k+=((w>>i)^(w>>a[i][0])^a[i][1])&1;
  h[k]++;
 }
 return [E.length,h];
}
function choose(n,k){let c=1;for(let i=1;i<=k;i++)c=c*(n+1-i)/i;return c;}

function power(c,n){let p=[1];for(let i=0;i<n;i++){const q=Array(p.length+c.length-1).fill(0);p.forEach((a,j)=>c.forEach((b,k)=>q[j+k]+=a*b));p=q;}return p;}
let checked=0;
for(const n of [4,5,6])for(const type of [2,3,4,22]){
 const pi=Array.from({length:n},(_,i)=>i);
 if(type===2)[pi[0],pi[1]]=[1,0];
 if(type===3)[pi[0],pi[1],pi[2]]=[1,2,0];
 if(type===4)[pi[0],pi[1],pi[2],pi[3]]=[1,2,3,0];
 if(type===22)[pi[0],pi[1],pi[2],pi[3]]=[1,0,3,2];
 const [e,h]=histogram(n,pi),ex=Array(e+1).fill(0);
 const [W,N,d,shift]=({2:[[1,1],n-2,1,1],3:[[1,3],n-2,2,0],4:[[1,6,1],n-3,3,1],22:[[1,1],2*n-6,1,2]})[type];
 power(W,N).forEach((a,j)=>ex[2*j+shift]=a*2**(e-d*N));
 if(String(h)!==String(ex))throw Error([n,type,h,ex]);checked+=2**e;
}
function atlas(F,c,b,f,a){
 function mom(T){
  const y=F.map((x,i)=>x*T**i),Z=y.reduce((s,x)=>s+x,0);
  const m=y.reduce((s,x,i)=>s+x*i,0)/Z,v=y.reduce((s,x,i)=>s+x*(i-m)**2,0)/Z;
  return [Z,m,v];
 }
 let low=-40,high=40;
 for(let i=0;i<60;i++){const l=(low+high)/2;if(mom(Math.exp(l))[1]<a/(2*c))low=l;else high=l;}
 const t=Math.exp((low+high)/2),[Z,m,v]=mom(t);
 return {I:a*Math.log(t)/2-c*Math.log(Z),t,K:Z**b*t**(-f)/Math.sqrt(2*Math.PI*c*v)};
}
function solve(A,B,low,high){
 for(let i=0;i<54;i++){const x=(low+high)/2;if(atlas(...A,x).I<atlas(...B,x).I)low=x;else high=x;}
 const a=(low+high)/2,S=atlas(...A,a),L=atlas(...B,a),g=Math.log(S.t/L.t)/2;
 const C=(A[3]===-.5?.25:.75)*L.K/S.K;
 return {a,g,C,shift:(A[3]===-.5?2:1)/g,offset:-Math.log(C)/g};
}
console.log({checked,odd:solve([[.5,.5],1,-2,-.5],[[.125,.75,.125],1,-3,-.5],1,2),even:solve([[.25,.75],1,-2,0],[[.5,.5],2,-6,-1],1.5,2)});

```
