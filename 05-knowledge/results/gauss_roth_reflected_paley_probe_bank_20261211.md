# A logarithmic reflected Paley probe bank reads the marked Roth relation

The [Paley(131) two-attachment collision](https://github.com/eliottcassidy2000/math/commit/f9b64622e787b8e26b5ed741c768fedfb64dfca7) ties the progression (0,1,2) with the nonprogression (0,1,10) after forgetting the root names. The repair here is not a larger unnamed deck. Keep one proposed midpoint and the pairing of two probes across it. A universal bank of O(log q) paired probes then certifies the exact additive relation over every odd finite field of size q ≥ 11, including when finite-field reduction identifies some of the three marks.

## Reader and elliptic distance law

Let χ be the quadratic character of F_q, extended by χ(0)=0. A mark b specifies the involution r_b(x)=2b−x. For an offset t, pair the probes b+t and b−t. The reading at endpoint a is
\[
 C_{(a-b)^2}(t)=\chi(t^2-(a-b)^2)
 =\chi(-1)\chi(b+t-a)\chi(b-t-a).
\]
A zero is an erasure, not evidence against the progression. For q ≡ 3 mod 4 the nonzero factors are ordinary Paley tournament arc signs. Thus this is a product of two arc signs on a marked reflection pair. Converse negates both factors, leaving comparisons unchanged. For q ≡ 1 mod 4 it is instead a quadratic-colored undirected read. The pairing is supplied transport, not claimed recoverable from the unnamed deck.

For squared addresses A and B, write d(A,B) for the number of t with nonzero opposite readings. If A,B are distinct and both nonzero, the quartic
\[
 E_{A,B}: u^2=(t^2-A)(t^2-B)
\]
has four distinct roots and its smooth projective model has two rational points at infinity. It is genus one and has a rational point. With Frobenius trace a_q=q+1−#E(F_q), the full character sum is −1−a_q, and exactly four terms vanish. Therefore
\[
 d(A,B)=\frac{q-3+a_q}{2}\ \ge\ \frac{q-3-2\sqrt q}{2}.
\]
The bound uses [Hasse's theorem](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1). If A=0 and B is nonzero, the three zero slots are 0 and the square roots of B. The sum over nonzero slots is −1−χ(−1), using \(\sum_t\chi(t^2-B)=-1\), obtained by factoring the hyperbola \(t^2-u^2=B\). Therefore d(0,B)=(q−2+χ(−1))/2, under the same lower bound. This separate degenerate case matters when reducing integer triples at multiple primes.

## One bank for every center and endpoint pair

Let N=(q+1)/2, the number of squared addresses including zero, and \(\kappa=(q+3+2\sqrt q)/(2q)<1\). With U pairs not yet separated, averaging over t leaves at most κU unseparated. Greedily choose the best offset until no pairs remain; any integer k with \( \binom N2\kappa^k<1 \) suffices. The same bank works at every b by translation. Repeated offsets, their negatives, and offset zero cannot improve the greedy score (zero never separates). Keeping only the reflected orbit and two signs suffices, and all q possible observation sites are unnecessary.

At b, reject if the readings of a and c at any bank offset are opposite and nonzero; otherwise accept. By the distance result and bank construction, acceptance is exactly \((a-b)^2=(c-b)^2\). Over an odd field, that says **a=c or a+c=2b**. Distinct endpoints give the desired midpoint test. All three potential midpoints may be read without choosing an ordering of the original triple.

There is a matching order-of-growth lower bound for this erasure-robust interpretation. Each address defines a subcube of compatible binary completions. Any pair must have disjoint subcubes. For a bank of k distinct nonzero offset orbits, exactly k addresses have one erased coordinate and the others have none, so \(N+k\le 2^k\). In particular this gives 7 ≤ k_min ≤ 8 at q=131, without an optimality claim for the displayed bank.

## Keeping the midpoint through CRT

At any center y a bank comparison tests the equation \((a-c)(a+c-2y)=0\). Thus at two centers b and b+1, acceptance at both is equivalent to a=c. Use these outcomes as follows:
- If the original comparison at b rejects, the progression equation is false.
- If that comparison accepts and the shifted comparison rejects, a≠c and b is the midpoint.
- If both accept, a=c. Compare a and b at center b, i.e. compare \((a-b)^2\) with the zero address. The equation holds exactly if this comparison accepts.

This resolves all collisions using the same offset bank at only two centers. No separate visibility of the field labels of a or c is needed beyond that required to perform marked transport. The zero-address comparison uses the same observations at b and a known reference column.

For marks in [0,H], choose distinct primes p≥11 with product P>2H. At every prime use the collision-safe two-center test at the **same** proposed integer midpoint b. Local acceptance is exactly \(p\mid(a+c-2b)\), even at primes dividing \(a-c\). Consequently CRT gives exact integer acceptance. Allowing the accepted midpoint to change with p does not give this proof. This is a local-to-global certificate for a specified triple, not a density estimate for finding one. It does not prove effective rational approximation or provide an absolute shtuka.

## Exact replay (Node.js)

The greedy reduction at 131 starts with 2145 address pairs and leaves 1089, 545, 265, 122, 51, 18, 5, 0. This includes the zero address. The original progression passes only at 1; the nonprogression fails at every candidate mark.

~~~js
const p=131, n=(p-1)/2, chi=Array(p).fill(-1);
chi[0]=0;
for(let i=1;i<=n;i++)chi[i*i%p]=1;
const mod=x=>(x%p+p)%p;
const read=(t,d)=>chi[mod(t*t-d*d)];
let pairs=[];
for(let i=0;i<=n;i++)for(let j=i+1;j<=n;j++)pairs.push([i,j]);
const sep=(t,[i,j])=>read(t,i)*read(t,j)===-1;
const bank=[], sizes=[pairs.length];
while(pairs.length){
  let tbest=0, cut=0;
  for(let t=1;t<=n;t++){
    const hits=pairs.reduce((s,pair)=>s+Number(sep(t,pair)),0);
    if(hits>cut){tbest=t;cut=hits;}
  }
  if(!cut)throw Error("a pair was not separable");
  bank.push(tbest);pairs=pairs.filter(pair=>!sep(tbest,pair));
  sizes.push(pairs.length);
}
const marks=X=>X.filter((b,i)=>{
  const [a,c]=X.filter((_,j)=>j!==i);
  return !bank.some(t=>sep(t,[a-b,c-b]));
});
const match=(a,c,b)=>!bank.some(t=>sep(t,[a-b,c-b]));
const exact=(a,b,c)=>match(a,c,b)&&(!match(a,c,b+1)||match(a,b,b));
let tested=0;
for(let a=0;a<p;a++)for(let c=0;c<p;c++){
  const b=0; // translation covers every b
  if(exact(a,b,c)!==(mod(a+c-2*b)===0))throw Error("collision-safe CRT");
  tested++;
}
console.log({bank,sizes,progression:marks([0,1,2]),nonprogression:marks([0,1,10]),tested});
if(String(bank)!=="1,2,7,21,62,49,53,22"
 || String(sizes)!=="2145,1089,545,265,122,51,18,5,0"
 || String(marks([0,1,2]))!=="1" || marks([0,1,10]).length)throw Error("replay");
~~~
