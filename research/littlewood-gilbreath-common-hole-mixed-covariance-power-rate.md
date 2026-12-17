# Common-hole prime-word counts have a power-rate covariance bound

This strengthens the [six-type common-hole packing estimate](https://github.com/eliottcassidy2000/math/blob/6b222aa26ad7b7c7b20c8b2a4a705c9ec9405868/research/gilbreath-cap8-many-window-common-hole-concentration.md). In that finite random sieve, for each prime p≤Y outside the fixed wheel M choose one uniform missing residue, independently over primes; the same choice is used for every word and every start. Let A and B be two fixed admissible words of sizes a and b, with assigned start classes mod M valid at every fixed wheel prime. Let their search intervals contain N_A and N_B candidate starts, respectively. Intervals may overlap, agree, or be far apart. Write Z_A,Z_B for the survivor counts. Then, uniformly in both interval positions and in Y≥3,
```
|Cov(Z_A,Z_B)| / (E Z_A · E Z_B)
    ≤ C_(a,b,M) (1+log Y)^(ab) / max(N_A,N_B).
```
Assume N_A,N_B≥1. This also applies to A=B and the same search interval, where the left side is relative variance. In particular for all six 41-site cap-eight types and Y=41k, counts in their common packing scale N≈k(log k)^41 have relative standard deviation at most N^(-1/2+o(1)). For any fixed ε>0, the chance that any type misses its mean by more than a fraction N^(-1/2+ε) is O(N^(-2ε+o(1))). The parameter N here is the physical interval length; fixed M changes only constants. The exponent 1681 in the logarithmic variance bound is not claimed optimal. No independence between counts and no assertion about actual primes is used.

## Proof: use exact signed residue incidence instead of a truncated product

Take a pair of candidate starts x for A and x' for B, physical difference d=x'−x. Use a_p,b_p for the sizes of A and B reduced mod p and I_p(d) for the size of A ∩ (B+d) in that ring. The local ratio of joint survival to independent marginal survival is
```
R_p(d) = [1−(a_p+b_p−I_p(d))/p] / [(1−a_p/p)(1−b_p/p)].
```
Its mean over the ring is 1, since each pair of occupied residues produces precisely one value of d and hence the mean of I_p is a_p b_p/p. This uses literal intersections, as in the [common-start occupancy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/bde5ebc1b093051326681cd3b472022af00f2b24/abstract-concepts/common-start-occupancy-of-translated-prime-words.md). It is a finite-window variant of the Euler-product averaging viewpoint in [Kowalski's primary account](https://people.math.ethz.ch/~kowalski/singular-series-distribution.pdf).

At p>2(a+b), write R_p = c_p(1+I_p/(p−a_p−b_p)), where c_p is its value when I_p=0 and 0<c_p≤1. Expand I_p(d) as the sum, over all pairs of residues, of the indicator of their difference. Multiply out over these large primes. Each term is now a nonnegative coefficient times the indicator of **one** residue class mod a squarefree q (the empty term q=1 is included). There is no need to group repeated CRT classes to bound the sum of the coefficients: it is
```
∏_(2(a+b)<p≤Y, p∤M) c_p [1+a_p b_p/(p−a_p−b_p)]
      ≪_(a,b) (1+log Y)^(ab).
```
Indeed the bracket is ≤1+ab/p+O_(a,b)(p^-2), and Mertens gives the estimate.

The finitely many small-prime factors form one nonnegative periodic function F of period Q, coprime to q and M, whose sum over a period is Q by their exact local means. Fix x and average over N_B successive progression indices for x'. On each of the Q possible phases of F, the additional q-congruence gives one index class mod Qq. Its count differs from N_B/(Qq) by at most one, even if Qq exceeds N_B. Therefore replacing the averaged weighted term by 1/q costs at most Q/N_B. Summing the discrepancies with the coefficient bound gives the desired estimate. The ideal averaged sum is exactly 1, either by factoring its CRT means or by taking a full product period. Then average over x. Swap A and B to get the larger denominator. The proof handles pairs with identical sites or literal overlaps without deleting them as exceptional pairs: those overlap classes are carried through the same indicators.

For a fixed finite menu, there is also a deterministic selection principle. Use the sum over types of squared relative deviations as the nonnegative objective. Its mean has the bound just proved. Reveal one prime's hole at a time and choose a residue whose conditional objective is no larger than the previous conditional mean; such a residue always exists by averaging. The needed conditional first and second moments are finite products of known single- and double-survival ratios. This is an explicit finite rule, not a claim of efficient bit complexity. It preserves the existing common-hole packing constant and replaces the unspecified relative fluctuation by a power-rate error for the packing-scale search.

## Exact numerator replay on small banks

The direct comparison below checks the CRT expansion against all marked pairs, first for two different word types and then for an overlapping same-word experiment. In the replay all primes can use a signed constant term; in the bound only the fixed tiny-prime bank is kept signed, or equivalently represented by its nonnegative phase weights.

```js
function check(A,B,M,Y,N1,N2,r1,r2){
const isP=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(i=>p%i);
const ps=Array.from({length:Y+1},(_,p)=>p).filter(p=>isP(p)&&M%p);
let factors=[];
const mod=(x,p)=>(x%p+p)%p;
for(const p of ps){
 const a=[...new Set(A.map(x=>mod(x,p)))], b=[...new Set(B.map(x=>mod(x,p)))],I=new Map();for(let x of a)for(let y of b){const d=mod(x-y,p);I.set(d,(I.get(d)??0)+1);}
 // integer numerator of the local joint/marginal ratio; common denominator is (p-a.length)*(p-b.length).
 factors.push({p,b0:p*(p-a.length-b.length),I,den:(p-a.length)*(p-b.length)});
}
let sum=0n, expansion=0n;
for(let j=0;j<N1;j++)for(let k=0;k<N2;k++){
 let d=r2-r1+M*(k-j),num=1n;
 for(const {p,b0,I} of factors)num*=BigInt(b0+p*(I.get(mod(d,p))??0));
 sum+=num;
}
function gcd(a,b){while(b){let t=a%b;a=b;b=t;}return a;}
function go(q,r,w,i){
 if(i===factors.length){let count=0;for(let j=0;j<N1;j++)for(let k=0;k<N2;k++)if(mod(r2-r1+M*(k-j),q)===r)count++;
 expansion+=w*BigInt(count);return;}
 const {p,b0,I}=factors[i];go(q,r,w*BigInt(b0),i+1);
 if(gcd(q,p)!==1)throw Error("CRT");for(const [a,n] of I){let t=r;while(t%p!==a)t+=q;go(q*p,t,w*BigInt(p*n),i+1);}
}
go(1,0,1n,0);
if(sum!==expansion)throw Error("numerator");
return String(sum);
}
if(check([0,2,6],[0,4,10],6,17,11,15,5,1)!=="22252450220") throw Error("mixed");
if(check([0,2],[0,2],2,13,12,8,1,1)!=="292837545") throw Error("same");
```
