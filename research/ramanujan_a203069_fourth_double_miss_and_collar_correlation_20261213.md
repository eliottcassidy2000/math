# Fourth A203069 double miss and the two least composite-collar moduli

**Exact finite enumeration:** the fourth consecutive pair of primes whose primality A203069 never queries is **2,722,857,425,033 and 2,722,857,425,039**. Both integers still occur in the permutation. **Unconditional arithmetic:** the least possible modulus of a progression in the fixed 47 mod 210 wheel class that forces both auxiliary collars composite is 30,030; without requiring that wheel class for all parameters, the least modulus is 143. **Conditional:** Hardy–Littlewood predicts genuine negative dependence of the two collar-primality flags when the eleven required primes are present.

## 1. Fourth pair

Use the [exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb): beyond the prefix exception, test centers p congruent to 47 modulo 210 with all p+B prime for B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}. Both p−36 and p−34 must be composite. Extending the [third-pair sieve](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) through the fourth center leaves exactly two full eleven-prime tuples after the third:

| Center | p−36 | p−34 | Double miss? |
| ---: | --- | --- | --- |
| 2,356,607,730,797 | prime | composite | No |
| 2,722,857,425,027 | composite | composite | Yes |

At the fourth center the full factorizations are 11·17·97·113·263·5051 and 167·34327·474977. The two flagged primes differ by six; the collar theorem establishes that they are consecutive. The finite replay visits 33,629,815 centers after the wheel through 29, and 13,539 survive the sieve through 997. Trial division independently checks every surviving probable-prime tuple. No hypothesis about deterministic Miller–Rabin thresholds is used.

## 2. Minimal progression and exact classification

Write the progression as p=r+Mt, with M>0. By admissible we mean that the eleven forms p+B have no fixed prime divisor of their product; we do not assume that they are simultaneously prime infinitely often. The base offsets force every **successful prime center** into 47 mod 210, apart from small equality exceptions. This does not force 210|M under admissibility alone: at a prime not dividing M it restricts the parameter t instead. Requiring every center in the progression to be in that wheel class does force 210|M and r≡47 mod 210.

By Dirichlet's theorem, p+c is eventually always composite on this progression iff gcd(M,r+c)>1. The forward direction is Dirichlet's infinitude theorem when coprime; the reverse is divisibility for all sufficiently large t. This is a one-form use of Dirichlet's L-functions, not a simultaneous-primes theorem or an appeal to GRH. Thus the complete test is: avoid the forbidden residues of B at every prime dividing M, and find one prime factor of each of gcd(M,r−36) and gcd(M,r−34). At primes not dividing M, admissibility follows from the base tuple's admissibility. The two certificate primes must be different because they are odd and the collars differ by two. Neither can be at most 7, where the unique base residue avoids both collars. At 11 both can be individually killed, but at distinct residues. At 13 only the −34 collar can be killed without also killing a required prime. Hence M≥11·13 for mere admissibility, with r=47 the unique class at equality. If every center must lie in the 47 mod 210 class, the minimum is instead 210·11·13, also with r=47 unique by CRT. See [Fermat's distinction and proof](https://github.com/eliottcassidy2000/math/commit/496fd00e530d28b5efd35420d842b28ab5d44e4f).

At modulus 30,030 there are nine base-allowed classes. The small-prime sieve forces both collars composite in only r=47; only −36 in r=6977,27767; only −34 in r=4247,8237,25037,27347; neither in r=5927,15167. Here “forces” means divisible by a wheel prime, with small equality exceptions duly removed. The third pair lies in class 27347; the fourth lies in 27767, where 11 certifies −36 but 167, outside the wheel, certifies −34. More generally every genuine double miss past the prefix lies in at least one admissible composite-collar progression, obtained by adjoining one prime divisor of each composite to the base wheel. Such divisors are smaller than every required prime, so none kills a base form.

## 3. The two marginal sieve costs do not multiply

For each prime q put m=q−|B mod q|. Conditional on base survival at q, the center residue is uniform in the m allowed classes. Define d₁,d₂∈{0,1} by whether the respective collar removes an additional class. The two additional classes, if both live, are distinct (the only prime dividing the offset difference is 2, where neither is live). The exact local moments for the collar survival bits are (m−d₁)/m, (m−d₂)/m, (m−d₁−d₂)/m. Thus the joint-to-product ratio is 1 if either collar is blocked already, and 1−1/(m−1)² otherwise. At q=11 this is 3/4; at q=19 it is 48/49. When both are live the local 2×2 probability table for the two survival bits has determinant −1/m², hence cannot be an outer product. CRT gluing multiplies the moment ratios, not the entries of the probability table.

Write S(A) for the Hardy–Littlewood singular series of offsets A, and B_i or B_12 for adjoining the corresponding collar(s). All four series are positive: the above local test gives nonzero allowed counts through 13, and larger primes cannot be completely covered. The infinite-wheel ratio is
`R = S(B_12) S(B) / [S(B_1) S(B_2)]`.
Every factor is known exactly, and for q>48 there are no collisions among offsets, so the factor is 1−1/(q−12)². The replay gives **0.72295 < R < 0.72299** using a rational partial product through 20,000 and the bound ∑_{j>N} (j−12)⁻² ≤ 1/(N−12) on its relative tail loss.

This comparison is unconditional for singular series and for complete finite wheels. Under the ordinary Hardy–Littlewood asymptotics for just these four tuples, the ratio of the joint to the product of the two actual conditional collar-prime probabilities *also* tends to R. No second-order asymptotic for the count of eleven-prime tuples is required: take the ratio of the four leading asymptotics since the log exponents cancel. The conditional covariance is then asymptotic to (R−1)S(B_1)S(B_2)/[S(B)²(log X)²]. Neither finite wheel behavior nor GRH for individual characters establishes the tuple asymptotics.

## Sources and transfer boundary

- [Hardy–Littlewood, Partitio Numerorum III, §§5.64–5.66](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5327-11511_2006_Article_BF02403921.pdf#page=61) reduces the prime-local factor to the number of distinct forbidden residues and justifies the absolutely convergent Euler product. Here quotienting four such products cancels all independent one-form renormalizations. 
- [September Gilbreath/Collatz archive, §4](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/forest_20260926_gilbreath.md#4-keeping-signs-makes-the-full-edge-transform-unimodular) distinguishes an algebraic edge transform from the retained feasibility data. The transferable move here is to retain named residue classes before contracting to moments: anonymous marginals do not say whether two forbidden classes were the same or different. This is a rank-one test for a finite marked gluing, not a result about consecutive-prime difference triangles or absolute shtukas.

## Replay (Node.js)

```js
const A=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const ps=[];
for(let p=2;p<=997;p++)if(ps.every(q=>p%q))ps.push(p);
const mask=p=>{
  const t=new Uint8Array(p).fill(1);
  for(const h of A)t[((-h%p)+p)%p]=0;
  return t;
};
let R=[47], M=210;
for(const p of [11,13,17,19,23,29]){
  const t=mask(p), S=[];
  for(let j=0;j<p;j++)for(const r of R)
    if(t[(r+j*M)%p])S.push(r+j*M);
  R=S; M*=p;
}
const T=ps.filter(p=>p>29).map(p=>[p,mask(p)]);
function compositeWitness(n,a){
  let e=n-1n,s=0,x=1n;
  while(e%2n===0n){e/=2n;s++;}
  while(e){if(e%2n)x=x*a%n;a=a*a%n;e/=2n;}
  if(x===1n||x===n-1n)return false;
  for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return false;}
  return true;
}
const prime=n=>[2n,3n,5n,7n,11n,13n,17n]
  .every(a=>!compositeWitness(BigInt(n),a));
function trial(n){
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}

const lo=724266510287,hi=2722857425027,points=[]; let visits=0,survive=0,scanned=lo;
R.sort((a,b)=>a-b);
OUT: for(let base=Math.floor(lo/M)*M;base<=hi;base+=M)for(const r of R){
 const p=base+r;if(p<=lo||p>hi)continue;
 scanned=p;visits++;
 let good=true;
 for(let j=0;j<T.length;j++){const [q,t]=T[j];if(!t[p%q]){good=false;break;}}
 if(!good)continue;
 survive++;
 if(A.every(b=>prime(p+b))&&A.every(b=>trial(p+b))){
  points.push([p,trial(p-36),trial(p-34)]);
  if(!points.at(-1)[1]&&!points.at(-1)[2])break OUT;
 }
}
if (JSON.stringify(points)!=="[[2356607730797,true,false],[2722857425027,false,false]]" ||
    visits!==33629815 || survive!==13539 || scanned!==hi ||
    hi-36!==11*17*97*113*263*5051 || hi-34!==167*34327*474977)
  throw Error("unexpected sieve or collar result");
console.log({points,visits,survive,nextPair:[hi+6,hi+12]});

const sets=[A,[...A,-36],[...A,-34],[...A,-36,-34]], N=20000;
const wheel=new Uint8Array(N+1).fill(1);
let x=1n,y=1n;
for(let q=2;q<=N;q++)if(wheel[q]){
 for(let j=q*q;j<=N;j+=q)wheel[j]=0;
 const [m,m1,m2,m12]=sets.map(S=>q-new Set(S.map(a=>(a%q+q)%q)).size);
 if(m*m12!==m1*m2){x*=BigInt(m*m12);y*=BigInt(m1*m2);}
}
const s=100000n, n=BigInt(N-12);
if(x*s*(n-1n)<=72295n*y*n||x*s>=72299n*y)throw Error("bad ratio bounds");
```
