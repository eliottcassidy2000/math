# Sharp Poisson(2) missing-mass bounds at every moment order

A continuation of the [five-moment certificate](https://github.com/eliottcassidy2000/math/blob/481bb0f5b2986ff5e57c7c425afa8227bdd7fbb0/research/erdos422-hofstadter-q-five-moment-omission-certificate.md) for [Erdős #422](https://www.erdosproblems.com/422). This is an exact moment theorem, with a separate finite Hofstadter computation. It is not a proof of permanent omissions.

## All orders

Let X be Poisson(2) and let C be a nonnegative integer random variable whose first d binomial moments equal those of X. Let d=r+2 be odd, r≥1. The sharp lower bound on P(C=0) is

    w_r = sum_{i=0}^r (-2)^i/i! + 2^(r+1)/((r+3) r!).

The next, even, moment gives the same infimum, but it is no longer attained. For d=3,5,7,9 the bounds are 0, 1/9, 2/15, 142/1050 (=71/525). The gap to e^(-2) is asymptotic to 2^(r+2)/(r+3)!, by subtracting the correction in w_r from the first three terms of the alternating exponential remainder (subsequent terms are smaller by O(1/r)).

### Dual and primal certificates

Write A={0,1,…,r,r+2,r+3}. Let L_j be the cardinal interpolation polynomial at j in A. L_0(c) = product_{a in A, a>0}(1-c/a) is a minorant of the zero indicator on the nonnegative integers: the root at 1 and adjacent pairs (2,3),…,(r-1,r),(r+2,r+3) give the sign. Thus E L_0(X) is a lower bound.

For 0≤j≤r put k=r-j. Poisson size shifting, E[(X)_j f(X-j)]=2^j E f(X), gives
    E L_j(X) = (2^j/j!) [ sum_{i=0}^k (-2)^i/i!
                            - (-1)^k 2^(k+1)/((k+3)k!) ].
For example, after the shift the expectation in brackets is (-1)^k times [t^k] of
    e^(2t) [ 1/(1+t) + (4(1+t)-4k-8)/((k+2)(k+3)) ].
Here the quadratic after shifting is (X-k-2)(X-k-3) and the binomial factor is binom(X-1,k), so this follows from E[(1+t)^X]=e^(2t) and its first two derivatives. At the extra two nodes, the weights are 0 at r+2 and 2^(r+2)/(r+3)! at r+3 (shift by r+1). The brackets for k=0,…,4 are 1/3,0,1/5,1/9,1/7. For odd k≥5 the alternating sum is ≥1/15 and the correction adds; for even k≥6 it is ≥e^(-2) and the subtracted term is at most 128/(9·720). Thus all the weights are nonnegative. By interpolation their sum is one and they match the first d moments. This atomic measure attains the lower bound. The same proof shows uniqueness of the minimizer: equality forces support in A, and interpolation fixes all its weights.

For d+1 let G(c)=product_{a in A}(c-a); it is zero on A and positive at every positive nonnode (it is a positive multiple of -c L_0(c)). So the d-minimizer cannot match the next moment, since E G(X)>0. To approach the same value while matching d+1, mix the minimizer with ε times the Poisson law, add mass t=(1-ε) E G(X)/G(M) at a large integer M, and subtract t L_j(M) at each j in A. This preserves expectations through degree d by interpolation and repairs the remaining expectation of G. Each subtraction is O(1/M); every node has a positive ε reserve. First let M grow, then let ε tend to zero. No finite choice attains the infimum.

## Exact finite calibration, with separate primal certificates

Use the legal prefix of 8,388,608 terms and the band [2^20,2^21). There are 141,826 unvisited labels (13.52558136%). The histogram, indexed by visit count, is
    141826,284356,283703,189031,93984,38106,12629,3732,957,195,51,3,3.
The exact bounds using only the stated number of **measured** moments are:

| order | positive polynomial roots | sharp bound |
|---:|---|---:|
| 5 | 1,3,4,6,7 | 58637512/528482304 = 11.09545420% |
| 7 | 1,2,3,5,6,8,9 | 1810803600/13589544960 = 13.32497597% |
| 9 | 1,2,3,4,5,6,7,9,10 | 64289060640/475634073600 = 13.51649602% |
| 11 | 1,2,3,4,5,6,7,8,9,11,12 | 6793451078400/50226958172160 = 13.52550767% |

Notice the measured-law roots need not equal the Poisson roots. The replay verifies exact signs of the primal weights (interpolation expectations against the observed histogram), so these are optimality certificates, not a search over a finite candidate list. Order 13 ordinary Bonferroni is already exact here since the measured counts are all ≤12.

```js
const B=2**20,N=8*B,q=new Int32Array(N+1),count=new Uint32Array(B);
q[1]=q[2]=1;
for(let n=3;n<=N;n++){
  const a=n-q[n-1],b=n-q[n-2];
  if(a<1||b<1||a>=n||b>=n)throw Error("illegal "+n);
  const v=q[n]=q[a]+q[b]; if(v>=B&&v<2*B)count[v-B]++;
}
const h=[]; for(const c of count)h[c]=(h[c]||0)+1;
if(h.join()!=="141826,284356,283703,189031,93984,38106,12629,3732,957,195,51,3,3")throw Error("histogram");
const rows=[[1,3,4,6,7],[1,2,3,5,6,8,9],[1,2,3,4,5,6,7,9,10],[1,2,3,4,5,6,7,8,9,11,12]];
const wanted=["58637512/528482304","1810803600/13589544960","64289060640/475634073600","6793451078400/50226958172160"];
rows.forEach((R,i)=>{
  const A=[0,...R];
  for(const j of A){
    const other=A.filter(a=>a!==j);
    const f=c=>other.reduce((u,a)=>u*BigInt(c-a),1n);
    let den=f(j)*BigInt(B), num=h.reduce((u,v,c)=>u+BigInt(v)*f(c),0n);
    if(den<0n){den=-den;num=-num}
    if(num<0n||(j===0&&num+"/"+den!==wanted[i]))throw Error("certificate");
  }
});
```

## Transfer to infinite Q (conditional)

Subtract the fraction of band labels that make a late *first* appearance after the horizon, as in the five-moment note. Seven Poisson moments and o(B) late first hits give a permanent missing fraction ≥2/15-o(1) in [B,2B). If **all** fixed moments converge to Poisson(2), the stopped omission fraction tends to e^(-2), by the lower ladder above and upper Bonferroni. The same limit for permanent omissions follows if the late-first-hit fraction is o(1). For example, a globally legal trajectory with liminf Q(n)/n>1/4 would have no late band hits after 8B for large B, but this slope condition and the moments are unproved. If the uniform band limits hold for all large integer B rather than only dyadic B, summing successively halved bands gives natural density e^(-2).

Archive input: [stopped parent drift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-stopped-parent-drift-sparse-jump-cost.md) separates proving the slope (address recursion) from estimating occupancy; the [one-year navigation bank](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S111-plus.md) points to Session133's bounded spectrum certificates, the analogue of matching a finite readout with a finite exact witness.
