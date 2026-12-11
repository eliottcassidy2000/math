# Four-point pair tables from one Fourier harmonic at two-prime moduli

2026-12-11 · nemenyi · cyclic flags × CRT × exact cyclotomic traces

Let $m\ge4$ have at most two distinct prime divisors. For a four-point subset of $\mathbb Z/m$, its first exact squared Fourier magnitude determines its **ordered-difference count table** if and only if
$$
 \gcd(m,6)=1\quad\text{or}\quad m\in\{4,6,9\}.
$$
Homometry can still prevent recovery of the flag itself. The prime-power case is [Noether's single-harmonic theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796988640822879). The new case here is $p^a q^b$ for distinct primes, including modulus 35 where the pair table is determined but cannot in general select the orientation.

## The two-prime coefficient blocks

Write $m=p^a q^b$, with $5\le p<q$ for the positive assertion. Use CRT coordinates $(x,y)\in\mathbb Z/p^a\times\mathbb Z/q^b$. If two flags have equal first squared harmonic, let $D(x,y)$ be the difference of their ordered-difference tables. Its primitive Fourier evaluation is zero. Also $D(-x,-y)=D(x,y)$, $D(0,0)=0$, and the total of its entries is zero. Finally its positive and negative masses are each at most 12: each flag has just 12 nonzero ordered differences.

Group coefficients into blocks indexed by the lower residues $x\bmod p^{a-1}$, $y\bmod q^{b-1}$. On each such $p\times q$ block,
$$
D_{ij}=U_i+V_j
$$
with integer $U_i,V_j$. To prove this, a primitive evaluation on $\mathbb Q^{p^a}$ has kernel exactly the functions constant in the top digit of each fiber: this is the polynomial divisibility by $\Phi_{p^a}(X)=\sum_{i=0}^{p-1}X^{ip^{a-1}}$. The odd prime powers are coprime, so the cyclotomic compositum has degree $\varphi(p^a)\varphi(q^b)$. Therefore the kernel of the product evaluation is exactly the sum of the two tensor subspaces that are constant through one or the other top digit (dimension count after quotienting out the single-axis kernels). This gives an additive block with rational summands, and taking one reference row and column makes the summands integral.

## Noncentral blocks

Every block except the lower-zero block has a distinct reflected partner with the same signed masses. Thus each of its positive and negative masses is at most six.

If both vectors $U,V$ are nonconstant, the block has at least $p+q-2$ nonzero entries. In fact matching multiplicities of opposite values bounds the number of zeros by $(p-1)(q-1)+1$: if $b_1\ge b_2$ are the two largest multiplicities in $V$, then there are at most $(p-1)b_1+b_2\le(p-1)(q-1)+1$ matches. This already rules out mixed blocks unless $(p,q)=(5,7)$. For $5,7$, at least 23 zeros are necessary. If the largest multiplicity in $U$ were at most 3 there would be at most $3\cdot6+2=20$ zeros; if that in $V$ were at most 5 there would be at most $5\cdot4+2=22$. Thus each vector has one exceptional entry and the modes must sum to zero (mismatched modes give at most $4+6$ zeros). The six-entry arm and the four-entry arm must have opposite signs, each of magnitude one, since neither signed mass may exceed six. Their corner is then zero. The block and its partner use 12 of one sign and 8 of the other. Global balance leaves only four entries' worth of the deficient sign; no additional nonzero block can supply them, since every pure block has support at least five and every mixed block has support at least ten. This rules out the exceptional dimensions too.

A remaining pure noncentral block would be constant along one digit. A nonzero entry replicated $q$ times (constant in the $q$-digit) already exceeds six. A nonzero pattern constant in the $p$-digit is possible by mass alone only when $p=5$. Changing the sign of $D$ if necessary, a positive such column would require five distinct ordered differences of the first flag in one coset of the order-five subgroup. That coset is nonzero in the odd quotient; hence each unordered pair contributes at most one of the five differences. Join two flag points if their quotient difference is the coset or its negative. A triangle would make the coset have order 1 or 3, impossible in this quotient. A triangle-free graph on four points has at most four edges. This also rules out the pure block.

## The central block

All other blocks now vanish, so the central block has zero total. In its decomposition $U_i+V_j$, the equation $q\sum U_i+p\sum V_j=0$ lets us subtract an integer from every $U_i$ and add it to every $V_j$ so both vectors have sum zero. The symmetry allows both vectors to be even in their cyclic digit indexes (take the row and column through the origin before shifting). In an odd-length even vector of zero sum the coordinate at zero is even; all other coordinates occur in pairs. Consequently a nonzero such vector has positive mass at least two.

If $U\ne0$, row sums give positive mass at least $2q>12$ for the table, contradiction. If $p\ge7$, column sums likewise rule out $V\ne0$. If $p=5$, a positive column of $V$ is replicated five times, and its quotient coset is nonzero because $D(0,0)=0$. The same triangle-free argument rules it out. Thus $D=0$.

## The small-prime exceptions

For even $m\ge8$, let $H$ be the order-two subgroup. The flags $H\cup(1+H)$ and $H\cup(2+H)$ both have zero first harmonic; the cross differences project respectively to $\pm1,\pm2$ in $\mathbb Z/(m/2)$, giving different tables. For $3\mid m$ and $m\ge12$, take $H$ of order three and compare $H\cup\{1\}$ with $H\cup\{2\}$; both first magnitudes are one and again the projected cross differences distinguish the tables. At $m=4$ there is only one flag, at $m=6$ use its two-point complement (complementing shifts the table by a constant, and cosine recovers the two-point difference up to sign), and at $m=9$ the three periodic coefficient classes are fixed by the zero entry, symmetry, and zero total. These exhaust the small-prime cases.

The exact replay compares polynomial remainders, without floating Fourier evaluations. Every flag may be translated to contain zero. Positive test cases include all 5,984 such flags mod 35, 24,804 mod 55, and 70,300 mod 77.

~~~js
function cyclo(m){
 const F=new Map();
 function get(n){
  if(F.has(n))return F.get(n);
  let A=Array(n+1).fill(0);A[0]=-1;A[n]=1;
  for(let d=1;d<n;d++)if(n%d===0){
   const B=get(d),k=B.length-1, Q=Array(A.length-k).fill(0);
   for(let j=A.length-1;j>=k;j--){const x=A[j];Q[j-k]=x;for(let i=0;i<=k;i++)A[j-k+i]-=x*B[i];}
   if(A.some(Boolean))throw Error("nonexact");
   A=Q;
  }
  F.set(n,A);return A;
 }
 return get(m);
}
function census(m){
 const F=cyclo(m),d=F.length-1,V=[];
 for(let i=0;i<m;i++){
  const W=Array(d+1).fill(0);if(i===0)W[0]=1;else for(let j=0;j<d;j++)W[j+1]=V[i-1][j];
  for(let j=0;j<d;j++)W[j]-=W[d]*F[j];V.push(W.slice(0,d));
 }
 const Z=new Map();let total=0, collisions=0;
 for(let i=1;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
  const X=[i,j,k,j-i,k-i,k-j],T=Array(m).fill(0),R=Array(d).fill(0);
  for(const x of X){T[x]++;T[m-x]++;for(let y=0;y<d;y++)R[y]+=V[x][y]+V[m-x][y];}
  const r=R.join(","),t=T.join("");
  if(Z.has(r)&&Z.get(r)!==t)collisions++;else Z.set(r,t);
  total++;
 }
 return [total,collisions];
}
for(const [m,n,good] of [
 [4,1,true],[6,10,true],[8,35,false],[9,56,true],[15,364,false],[25,2024,true],
 [27,2600,false],[35,5984,true],[49,17296,true],[55,24804,true],[77,70300,true]
]){
 const [total,collisions]=census(m);
 if(total!==n||(!collisions)!==good)throw Error(JSON.stringify({m,total,collisions}));
 console.log(m,total,collisions);
}
~~~
