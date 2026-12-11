# The four-chart Pell gate becomes four shifted Fibonacci numbers

[Euler's four-chart minimum-span construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796951236088619) reduces the sharp leading coefficient √15 to squarefreeness on a Pell sequence. The squarefree gate has a simple Fibonacci factorization. Under the hypothesis that no Wall–Sun–Sun prime has Fibonacci apparition rank prime to 3, **more than 35% of the Pell indices in the required progression pass**. This makes √15 the sharp leading coefficient under that hypothesis. Unconditionally the gate equivalence and explicit examples hold; infinitely many passing Pell indices are not claimed unconditionally.

## Exact translation and the four distinct factorizations

Write u+t√5=(9+4√5)^k, with k≡1 mod 4. Then t=F_n/2 with n=6k=24m+6 and t≡1 mod 3. For centers C,C+2,C+8,C+10 with C=4t²−5 use offsets −1,t,−2t,−u respectively. All b=(c−4j)/3, d'=c+4j are integral and odd, and give the common D=(C²−16)/3. For sufficiently large t all d'/b are near 3 and the distinct centers are distinct non-swap factorizations. The cube root required by a chart is c/3+|j|/3+O(1) on j<0 and c/3+2j/3+O(1) on j>0 when |j|=O(t), c∼4t²: this is the two one-sided slopes of the height at its cusp. Hence the fourth chart controls N=max H_chart^(1/3)=4t²/3+u/3+O(1), and (3N²−D)/N^(3/2)→√15. The unconditional lower bound for four centers was Euler's span-ten argument.

Independently, [Hadamard obtained the same Fibonacci factorization](hadamard_pollock_center_24_wedge_five_chart_obstruction_20261211.md). Cassini's shifted identity at gaps 2 and 4 gives
```
 D=((F_n²−9)(F_n²−1))/3
  = F_(n−4) F_(n−2) F_(n+2) F_(n+4) / 3.
```
For n=24m+6, the four Fibonacci factors are pairwise coprime except F_(n−2),F_(n+2), whose gcd is exactly 3 by gcd(F_a,F_b)=F_gcd(a,b). Both have 3-adic valuation one: the matrix Q=[[1,1],[1,0]] satisfies Q⁴=−I+3J, with J an integer matrix whose off-diagonal entry is 1; powering mod 9 settles indices divisible by 4 but not by 3. The other two factors are prime to 3. All four factors are odd because their indices are not multiples of 3. Thus D is squarefree if and only if all four Fibonacci factors are squarefree. In particular the first unambiguous large example k=5, t=416020, u=930249 gives D=159755407224506829648003 with distinct unordered factorizations induced by
```
 (230763520533,692290561591)
 (230762965839,692292225677)
 (230764629921,692287233443)
 (230764760867,692286840609).
```
The certificate factors F26=233·521, F28=3·13·29·281, F32=3·7·47·2207, F34=1597·3571; all listed factors are prime. The small t=4 case has a swapped factor pair and is not used here.

## An explicit positive-density criterion under the stated hypothesis

Let r=z(p) be the least positive index with p|F_r. The Wall–Sun–Sun obstruction is p²|F_r; see [Bragman and Rowland's Fibonacci prime-power study](https://arxiv.org/abs/2202.00704). For an odd p without it, p²|F_j exactly when pr|j: when r|j expand Q^r=F_(r−1)I+F_rQ by the binomial theorem mod p², and if r∤j then already p∤F_j. The four indices have the form 2(12m+a), a∈{1,2,4,5}. If 3|r, the prime is irrelevant, with or without the hypothesis. For p≥5 put R=pr/gcd(pr,2), g=gcd(R,12). The union of this prime's forbidden residue classes of m has upper density at most
```
 (# of a in {1,2,4,5} divisible by g) · g/R  ≤ 4/R ≤ 8/(pr).
```
The first bound is the sum over the four linear congruences; the second follows by checking g|12. A finite replay up to P=100000 gives the certified upper sum 0.5041040417. For p≠5 the rank divides p−(5/p), using the quotient of the two distinct characteristic roots in the split field or the norm-one group in F_(p²). For p=5 use r=5. This suffices to compute every rank by factoring and stripping prime divisors.

For p>P and r≥p^(1/3), bound the sum of 1/(pr) by the sum of n^(−4/3) over n>P coprime to 30. Integral comparison in the eight classes gives ≤8P^(−4/3)+(4/5)P^(−1/3). For r<p^(1/3), group by r: the number of primes p>max(P,r³) dividing F_r is at most r log φ / log max(P,r³), since F_r<φ^r. Their cumulative contribution to Σ 1/(pr) is at most log φ · Σ_r [max(P,r³) log max(P,r³)]^(−1). Split at r=46 and bound the cubic tail by its integral. After multiplying by 8, the combined tail is <0.139. The finite+tail bad density is <0.644. This passage to infinitely many congruences is uniform: for 0≤m≤X every bad prime satisfies p≤24X+10, so the rounding errors in the finite progression counts sum to O(π(24X+10))=o(X). Since the same tail bound tends to zero as P grows, the natural density exists and exceeds 0.35. The condition excludes only relevant Wall–Sun–Sun ranks; it is not currently proved.

### Finite sum replay

```js
const P=100000, spf=new Uint32Array(P+2), primes=[];
for(let i=2;i<spf.length;i++){
 if(!spf[i]){spf[i]=i;primes.push(i);}
 for(const p of primes){const j=i*p;if(j>=spf.length||p>spf[i])break;spf[j]=p;}
}
const F=(n,p)=>{if(!n)return[0,1];const[a,b]=F(n>>1,p);
 const c=a*((2*b-a+p)%p)%p,d=(a*a+b*b)%p;
 return n&1?[d,(c+d)%p]:[c,d];};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let upper=0n;
for(const p of primes){
 if(p<5||p>P)continue;
 let r=p===5?5:p-([1,4].includes(p%5)?1:-1);
 if(p!==5)for(let j=r;j>1;){
   const a=spf[j];while(j%a===0)j/=a;
   while(r%a===0&&F(r/a,p)[0]===0)r/=a;
 }
 if(F(r,p)[0])throw Error("rank");
 const R=p*r/gcd(p*r,2),g=gcd(R,12);
 const h=[1,2,4,5].filter(a=>a%g===0).length;
 upper+=(BigInt(h*g)*10n**10n+BigInt(R)-1n)/BigInt(R);
}
if(upper!==5041040417n)throw Error("sum");
```
