# The optimal bit-reversed gap heights have an exact arithmetic clock

Let H_m be the optimum largest gap at width 2^m in the strict bit-reversed comparison chamber. The [binary partition profile](https://github.com/eliottcassidy2000/math/commit/768b078da6c1b9fa9667272bd1a59fe2268531a5) describes the real size of H_m. Its residues have a different, exact clock.

**Proved.** Modulo 2^e the sequence (H_m) has smallest eventual period exactly 2^e for every e≥1. For e≥2, on the odd m within any sufficiently late period, the residues are precisely all the even residues, once each. In particular there is a unique compatible 2-adic index class at which these eventual periodic reads vanish. For example the zero-index class is 19 mod 32, 115 mod 512, 1139 mod 32768, and 33907 mod 65536.

## Finite matrix at every precision

Use the [weighted path transfer](https://github.com/eliottcassidy2000/math/commit/1d93495d5af154f34cabf7a62f7510a397194327), with transition matrix A_(k,j)=[x^j]P_k(x), so H_m=(A^m)_(0,0). The polynomials are P_0=2+x, P_1=1+4x+2x² and P_(k+2)=2xP_(k+1)+xP_k. A path can increase k by at most 1, and an increase k→k+1 has weight exactly 2^k. So to ever reach state K from zero incurs valuation at least K(K−1)/2. Modulo 2^e we may discard all states K and above for the first K with K(K−1)/2≥e. This keeps just O(sqrt(e)) states, independent of m.

Modulo 2 the rows of this truncation have exactly one live entry: the state map is k→k/2+1 for even k and k→(k−1)/2 for odd k. Its recurrent states are 0↔1 and, if present, 2→2, with every other state reaching one of them after at most L=ceil(log_2 K)+1 steps (above 2, k−2 at least halves). Hence (A²−I)A^L is even. The same is true with +I. For D=A⁴−I, multiplying the two congruences gives

    D A^(2L) ≡ 0 mod 4.

All matrices here are the integer truncation for the desired precision.

## A half-period flips one digit

For e≥3 write t=e−3. Once m≥2L ceil(e/2), the binomial expansion of (I+D)^(2^t) gives

    (A^(2^(e−1))−I) A^m ≡ 2^(e−3) D A^m mod 2^e.

Indeed D^j A^m is divisible by 2^min(2j,e) at that m. For 2≤j≤2^t the binomial coefficient has valuation at least t−v_2(j), and 2j−v_2(j)≥3; thus all nonlinear terms vanish. For e=3 there are no nonlinear terms.

The scalar read of D A^m is always 4 mod 8. To see this for every m, truncate directly at e=3, where the matrix is

    [ 2 1 0 ]
    [ 1 4 2 ]
    [ 0 4 9 ].

The first row of A⁴−I is (4,4,0) mod 8, and the first two coordinates of A^m e_0 sum to 1 mod 2 because they swap on the 0↔1 cycle. At e=2 the first row of A²−I gives a shift by 2 modulo 4 exactly when m is odd, and zero when m is even; H_m is odd exactly for even m already at e=1.

Consequently for every e≥3 and all sufficiently large m,

    H_(m+2^(e−1)) ≡ H_m+2^(e−1) mod 2^e.

Applying this twice gives period 2^e. The nontrivial half shift rules out every smaller eventual period dividing it. The e=1 and e=2 base patterns have the same exact power-of-two periods. At e=2 the odd m give 2,0; the half-shift formula inductively supplies the two lifts of each even residue at the next precision. There is therefore exactly one zero class modulo each 2^e in the eventual sequence. The compatible classes define one odd 2-adic integer. This describes the eventual modular sequence; it does not remove the precision-dependent finite initial transient.

## Replay

This verifies the period, half-shift, and unique zero against the exact small-state transfer through e=16.

```js
const wanted={5:19,9:115,15:1139,16:33907};
for(let e=1;e<=16;e++){
 let K=1;while(K*(K-1)/2<e)K++;
 const M=2**e,L=Math.ceil(Math.log2(K))+1,start=2*L*Math.ceil(e/2);
 const P=[[2,1],[1,4,2]];
 for(let k=2;k<K;k++){
  P[k]=Array(k+2).fill(0);
  P[k-1].forEach((v,j)=>P[k][j+1]+=2*v);
  P[k-2].forEach((v,j)=>P[k][j+1]+=v);
 }
 let v=Array(K).fill(0);v[0]=1;
 const xs=[];
 for(let m=0;m<start+2*M;m++){
  xs.push(v[0]);
  v=P.map(a=>a.reduce((s,c,j)=>(s+c*(v[j]||0))%M,0));
 }
 const zeros=[];
 for(let m=start;m<start+M;m++){
  if(xs[m+M]!==xs[m])throw Error("period");
  if(e>=3&&(xs[m+M/2]-xs[m]+M)%M!==M/2)throw Error("half");
  if(xs[m]===0)zeros.push(m%M);
 }
 if(zeros.length!==1||wanted[e]!==undefined&&wanted[e]!==zeros[0])throw Error([e,zeros]);
}
```

This modular clock concerns the minimum height of one prescribed sign chamber; it is neither a prime-gap bound nor a claim of integer periodicity for H_m itself.
