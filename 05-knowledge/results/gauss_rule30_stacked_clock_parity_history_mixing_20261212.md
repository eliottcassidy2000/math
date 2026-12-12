# Rule 30 keeps a sharp clock for t rounds with asymptotic probability 2^(-t)

**Proved, December 12, 2026.** For a fair binary circular word of length m, the parities of its weights at Rule 30 times 0,...,t become jointly uniform with exponentially small error for any fixed t. For a dyadic seam length in [Lagrange's fixed-tag optimal clock family](https://github.com/eliottcassidy2000/math/commit/d5a419596ace81ec9e2f0cc417ee6a220e44b84f), the proportion of initially viable clocks remaining viable at every one of the next t steps tends to **2^(-t)**. This survives letting t grow up to (1/6−ε)log₂ m, for any fixed ε>0. It concerns the global parity of a fair finite cyclic word, not the single-seed Rule 30 center or inverse damage.

## Exact signed transport

Rule 30 has binary local coordinate a+b+c+bc, where a is the left neighbor. Let F_j be the output at the origin after j steps on input coordinates −j,...,j. It is left permutive: F_j is x_(−j) plus a polynomial independent of that variable, by induction on the leftmost contributing input. Replace F_j for j≥1 by G_j=F_j+x_(−j)+x_(−j+1). These have the same summed parity on any circular word, while G_j depends only on the interval [−j+1,j] of length 2j. Use G_0=x_0.

For a binary mask u on times 0,...,t, put g_u=Σ u_j G_j, all over F₂. Write ℓ=2t. On the binary de Bruijn graph of states of length ℓ−1, give an edge with window w sign (−1)^g_u(w). Let M_u be its integer signed adjacency matrix. Then the exact number of words whose parity vector equals y is

    2^(−t−1) Σ_u (−1)^(u·y) tr(M_u^m).

Indeed the trace sums the products of edge signs over rooted circular words; finite Fourier inversion selects y. Thus the conditional survival fraction among initially odd words is obtained by dividing the all-ones count by 2^(m−1). For dyadic m, an odd seam word cannot have a shorter period (an even repetition would have even weight). All its translation orbits therefore have the same size m. Rule 30 commutes with rotation, so the word and necklace fractions coincide.

## Every nonzero character has a short negative loop at the zero state

Take the largest time j whose mask coefficient is nonzero. If j≥1, the product F_(j−1)^{center} F_(j−1)^{right} in the update is the only term that contributes to the mixed Boolean derivative in x_(−j+1), x_j. The first coordinate is the linear leftmost input of the center factor and is absent in the right factor. Thus the mixed derivative is the derivative of the right factor in its rightmost input. That derivative is nonzero: from an otherwise empty input a single one at the rightmost position travels on the left boundary of its cone with no competing active sites. Hence g_u has a nonlinear monomial through both end coordinates of [−j+1,j]. This monomial has maximal possible span 2j−1 and is the only member of its translation orbit in g_u; terms from earlier times cannot have that span. For j=0 a singleton suffices.

Now take cyclic length m₀=2ℓ−1. Each such span orbit has a unique long circular gap, so different linear shapes in a window of length at most ℓ cannot alias after circular translation. The coefficient of the distinguished monomial in the cyclic parity polynomial is therefore one. Keep all inputs outside its supporting length-ℓ block zero; the restricted polynomial still has that nonzero coefficient, so some supported word produces odd parity. Its complement arc contains ℓ−1 consecutive zeros. Thus the signed de Bruijn graph has a **closed walk at the all-zero state of length m₀ with negative product**. The all-zero walk of the same length has positive product. The argument uses polynomial coefficients over F₂ only to construct that opposite pair; the signed walk counts themselves are integers.

## Uniform quantitative bound

From any state reach zero in ℓ−1 prescribed transitions by appending zeros. Follow this common path by the two opposite walks just found. They end at the same state and cancel. Therefore for every nonzero u, the maximum absolute row sum of M_u^N for N=3ℓ−2 is at most 2^N−2. The trace estimate is

    |tr(M_u^m)|/2^m ≤ 2^(ℓ−1) (1−2^(1−N))^floor(m/N).

The zero-mask trace is 2^m. Hence the relative error of any parity-vector probability from 2^(-t−1) is at most the displayed bound times 2^(t+1)−1. This gives exponential convergence for fixed t. If t≤(1/6−ε)log₂ m, the contraction exponent grows at least as a positive power of m divided by log m, while the prefactor grows only polynomially. This proves the stated expanding-time claim too. No claim is made that 1/6 is sharp.

## Exact controls

For two Rule 30 steps, the all-odd history counts at m=8,16,32 are 48, 8192, and 536887296. In particular exact independence can fail in either direction at small sizes; the theorem is quantitative asymptotic uniformity. The replay compares the transfer with 197,556 literal initial-word computations and supplies the eight characteristic polynomials for t=2.

```js
function g(t,ys) {if(!t)return ys[0];let a=[0,...ys];for(let j=0;j<t;j++)a=Array.from({length:a.length-2},(_,i)=>a[i]^a[i+1]^a[i+2]^(a[i+1]&a[i+2]));return a[0]^ys[0];}
function trans(t,mask){
 const l=2*t,S=1<<(l-1),A=Array.from({length:S},()=>[]);
 for(let u=0;u<S;u++)for(let b=0;b<2;b++){
  const w=(u<<1)|b,y=Array.from({length:l},(_,i)=>(w>>(l-i-1))&1);
  let f=(mask&1)?y[t-1]:0;for(let j=1;j<=t;j++)if(mask>>j&1)f^=g(j,y.slice(t-j,t+j));
  A[u].push([w&(S-1),f?-1n:1n]);
 }return A;
}
function traces(A,max){const N=A.length,z=Array(max+1).fill(0n);for(let s=0;s<N;s++){let v=Array(N).fill(0n);v[s]=1n;z[0]++;
 for(let j=1;j<=max;j++){let q=Array(N).fill(0n);for(let u=0;u<N;u++)if(v[u])for(const [w,sgn] of A[u])q[w]+=sgn*v[u];v=q;z[j]+=v[s];}}
 return z;
}
function char(T){const c=[1n];for(let i=1;i<=T[0];i++){let a=0n;for(let j=1;j<=i;j++)a+=c[i-j]*T[j];a=-a;if(a%BigInt(i))throw Error("Newton");c.push(a/BigInt(i));}return c;}
function pop(x){let n=0;while(x){n^=x&1;x>>=1;}return n;}
function check(){
 let checked=0, values=[];
 for(let t=1;t<=3;t++){
  const TT=Array.from({length:1<<(t+1)},(_,u)=>traces(trans(t,u),64));
  for(const m of [2,3,4,5,8,16]){
   let total=0;const mask=(1<<m)-1;
   for(let w=0;w<=mask;w++){let x=w,ok=1;for(let j=0;j<=t;j++){if(!pop(x)){ok=0;break;}
     const a=((x<<1)|(x>>(m-1)))&mask,c=((x>>1)|((x&1)<<(m-1)))&mask;x=a^x^c^(x&c);
    }total+=ok;checked++;}
   const form=TT.reduce((s,T,u)=>s+(pop(u)?-1n:1n)*T[m],0n)/(1n<<BigInt(t+1));
   if(BigInt(total)!==form)throw Error([t,m,total,form]);
  }
  values.push([t,[4,8,16,32,64].map(m=>String(TT.reduce((s,T,u)=>s+(pop(u)?-1n:1n)*T[m],0n)/(1n<<BigInt(t+1)))),t===2?TT.map(T=>char(T).map(String)):null]);
 }
 return {checked,values};
}
console.log(check());
```
