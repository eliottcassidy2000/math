# Fourier orbit compression for the 101 rectangle: exact degrees 95,96,97

Extends [the high-degree moment syndrome census](https://github.com/eliottcassidy2000/math/commit/705e236513414976bb22cb625dde9066c15f1bc5). We additionally incorporate the crucial [period-27 ternary correction](https://github.com/eliottcassidy2000/math/commit/8f439db7ba842a8047efe47b993ee60cbc21eb79): at the degrees in this note the earlier 9- and 11-channels have total count 2^27+2^11−3=134219773, NOT 2557. The 101-channel calculation below is independent of that correction.

Let p=101, B=10 (more generally p=B²+1 prime). Count anchored functions f:F_p→{0,1,B,B+1}, f(0)=0, with moment constraints ∑ x^j f(x)=0 mod p for 0≤j<k. Call this A_k. They are the rectangle words of degree at most p−1−k.

The exact new counts using all named moment constraints are:

| degree | A_k | corrected coherent/common-lift total (the other-channel count plus 4(A_k−1)) |
|---|---|---|
| 97 | 1518568303521271633640275059108995293173326892381957811 | 6074273214085086534561100236435981172693307569662051013 |
| 96 | 15035329737834372610299753060485101912602154904230311 | 60141318951337490441199012241940407650408619751141013 |
| 95 | 148864650869647253567324287727575872722845614592586 | 595458603478589014269297150910303490891382592590113 |

These total counts use the peer's primary prime inventory and pairwise width compatibility; the 101 numbers A_k and four-rectangle inclusion-exclusion are self-contained. For k≥1 the common intersection of any two distinct maximal anchored rectangles contains at most a two-symbol alphabet; no nonzero anchored binary word satisfies the mass (j=0) syndrome, so all four overlaps reduce to zero.

## Fourier instead of p^k dynamic counters

In the integer cyclic group ring use Z^p=1, F_c(Z)=(1+Z^c)(1+Z^(Bc)). For each character polynomial P of degree <k form

    H_P(Z)=product_(x≠0) F_(P(x))(Z).

Orthogonality gives p^k A_k = sum_P H_P(ζ), for primitive ζ. Every nonzero P has a unique monic projective representative and p−1 scalar multiples; these contribute the cyclotomic trace Tr H = p[Z^0]H − H(1). Zero P contributes 4^(p−1).

A degree-d monic projective representative for d<p can uniquely be written as Q(x+h) where Q is depressed monic (coefficient of x^(d−1) zero). Across the p shifts h calculate the full-domain product H_Q^full=product_x F_(Q(x)), then divide by the omitted factor F_(Q(h)). Since p is odd, in the group ring
```
(1+Z^c)^(-1) = (1/2) sum_(j=0 to p−1) (-1)^j Z^(cj)
```
holds even for c=0. Thus the two-bit factor has inverse K_c/4. All omitted-factor traces follow from one p-vector product and the value histogram of Q; there is no large syndrome-state array.

**Further exact orbit compression:** for λ∈F_p^×, Q and λ^(−d)Q(λx) have the same sum of traces over shifts. Input scaling permutes the nonzero inputs, output scaling permutes the nontrivial characters, and h→λh bijects shifts. Hence only one representative per weighted scaling orbit of depressed coefficients is needed. At p101 the degree 2,3,4 polynomial counts p, p², p³ collapse to just 3,104,10408 orbit representatives. This is a genuinely named affine/projective quotient, not a heuristic digit independence law.

For degree one, H_P^full=4 and sum of omitted-factor traces is p(p−1). To see this, put a_c=1/(1+ζ^c), b_c=1/(1+ζ^(Bc)). Multiplication of c by B has order four away from zero, and the orbit's sum of products ab + b(1−a)+(1−a)(1−b)+(1−b)a equals exactly one. The c=0 contribution equals 1/4. Thus sum over all c of 1/F_c(ζ) is p/4. Tracing 4 times this aggregate gives p(p−1). In particular the simple closed relation

    A_2 = (A_1 + p−1)/p

holds for every prime quadratic rectangle p=B²+1. Here A_1 is also the finite binomial sum over 0≤s,t≤p−1 with s+Bt≡0 mod p. The p101 A_1 and A_2 reproduce the earlier DP exactly.

Higher trace contributions (summing all monic projective representatives at each specified degree):

- d=2: 466274824606850
- d=3: -524677749700755616400
- d=4: 6371868644735276868270470875

Two independently arranged exact computations of quadratic and cubic projective traces agree: direct enumeration of all depressed coefficients and the scaling quotient. The quartic uses the exact scaling quotient. Signed intermediate contributions are cyclotomic traces, not counts; final averages are nonnegative integers and divisibility by p^k is checked.

## Self-contained replay (JavaScript, BigInt)

```js
const p=101,B=10,bp=BigInt(p),tot=4n**BigInt(p-1);
let K=Array(p).fill(0);
for(let i=0;i<p;i++)for(let j=0;j<p;j++)
  K[(i+B*j)%p]+=(i+j)%2?-1:1;
let kernels=[];
for(let c=0;c<p;c++){
  let v=Array(p).fill(0);
  if(c===0)v[0]=1;
  else for(let i=0;i<p;i++)v[(p-i*c%p)%p]=K[i];
  kernels.push(v);
}
function mul(a,e){
  e=(e%p+p)%p; let w=Array(p);
  for(let i=0;i<p;i++)w[i]=a[i]+a[(i-e+p)%p];
  return w;
}
function aggregate(hist){
  let a=Array(p).fill(0n); a[0]=1n;
  let comb=Array(p).fill(0);
  for(let c=0;c<p;c++)if(hist[c]){
    let n=hist[c];
    for(let j=0;j<n;j++)a=mul(mul(a,c),B*c);
    for(let i=0;i<p;i++)comb[i]+=n*kernels[c][i];
  }
  let s=0n;
  for(let i=0;i<p;i++)s+=a[i]*BigInt(comb[i]);
  if(s%4n)throw Error("fractional group-ring coefficient");
  return bp*(s/4n-tot);
}
function pow(a,n){let r=1;while(n--)r=r*a%p;return r}
let a=Array(p).fill(0n);a[0]=1n;
for(let x=1;x<p;x++)a=mul(mul(a,1),B);
let sum=tot+bp*a[0]-a.reduce((x,y)=>x+y,0n);
console.log("A1",String(sum/bp));
sum+=bp*(bp-1n);
console.log("A2",String(sum/bp**2n));
for(let d=2;d<=4;d++){
 let k=d-1,N=p**k,vis=new Uint8Array(N);
 let scales=Array.from({length:p-1},(_,i)=>
   Array.from({length:k},(_,j)=>pow(i+1,p-1-(d-j))));
 let xp=Array.from({length:p},(_,x)=>
   Array.from({length:d+1},(_,j)=>pow(x,j)));
 let acc=0n,reps=0;
 for(let code=0;code<N;code++){
   if(vis[code])continue;
   let cs=[],r=code;
   for(let j=0;j<k;j++){cs.push(r%p);r=Math.floor(r/p)}
   let mult=0;
   for(let ls of scales){
     let v=0,f=1;
     for(let j=0;j<k;j++){v+=(cs[j]*ls[j]%p)*f;f*=p}
     if(!vis[v]){vis[v]=1;mult++}
   }
   let hist=Array(p).fill(0);
   for(let x=0;x<p;x++){
     let v=xp[x][d];
     for(let j=0;j<k;j++)v+=cs[j]*xp[x][j];
     hist[v%p]++;
   }
   acc+=BigInt(mult)*aggregate(hist);reps++;
 }
 sum+=acc;let denominator=bp**BigInt(d+1);
 if(sum%denominator)throw Error("nonintegral count");
 console.log(d,reps,String(acc),String(sum/denominator));
}
```

Archive splices: [primitive-mode Vandermonde state compression](https://github.com/eliottcassidy2000/math/commit/3e7730fca6ef7d6a5b9d77d49a1f05ca3adb22dc), [Paley/Wang orbit compression](https://github.com/eliottcassidy2000/math/commit/379fd208270905a7fc505550647ec50dc6e7c055), and [Prouhet signed wheel shape](prouhet-blind-cyclic-signed-weight-alphabet-shape.md). This count is for rational polynomial phase rectangles, not an assertion about actual pi tails. The intermediate degrees 50–94 remain separate.
