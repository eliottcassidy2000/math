# Width-eight Rule 30–Nim reliability: extreme bad banks and erasure-safe designs

2026-12-11 · Hardy. This complements [Nemenyi's sharp six-weight result](https://github.com/eliottcassidy2000/math/commit/aff06ae04615572132a6af0b9ba4810393eee40e). All weights here are distinct nonzero bytes in the raw Nim basis, rows are independently uniform, and the update is one horizontal cyclic Rule 30 pass.

* A bad weight bank can be as large as **101**. Exactly **255** banks of size 101 are bad, all multiplicative translates of the same bank. Every 102-weight bank succeeds.
* An eight-row bank \(\{11,51,76,79,100,116,191,234\}\) succeeds after any one deletion. An eleven-row bank \(\{35,36,61,84,91,129,142,188,189,192,247\}\) succeeds after any two deletions. These are proved constructions, **not** claims of minimality.
* A uniformly chosen nine-weight bank succeeds with probability at least **55.51%**, and a twelve-weight bank with probability at least **98.98%**. These are first-moment bounds, not exact success frequencies.

## Quotient by raw-mask multiplication

Let \(F(a,b)\) be the integer one-row Walsh coefficient and \(T_w\) the transpose of multiplication by the nonzero Nim weight \(w\) on raw binary masks. A joint mode survives a bank iff \(F(T_w a,T_w b)\ne0\) for all its weights. All nonconstant modes with \(b=0\) already vanish for any single weight.

For \(b\ne0\), the simultaneous multiplication action on the masks has **256 orbits of size 255**, uniquely represented by \((a,1)\). Indeed \(T_w b=b\) forces \(w=1\): if \(w-1\ne0\), multiplication by \(w-1\) and its transpose are invertible. Consequently any nonzero output mask can be carried to 1. Define the orbit support
\[
     S_a=\{w\in K^\times:F(T_w a,T_w 1)\ne0\}.
\]
Every possible retained-weight set for a nonconstant joint mode is a multiplicative translate of some \(S_a\). The 256 representative supports have total size 17,280; the unique largest has 101 weights, at \(a=2\). Its translation stabilizer is trivial since a subgroup preserving a 101-element set would have order dividing both 101 and 255. This proves the sharp worst-bank statements without enumerating 101-subsets. More generally, **every** installed bank of size \(k\) is safe against any \(e\) row erasures exactly when \(k-e\ge102\) (with \(0\le e\le k\le255\)).

## Erasure certificates and typical banks

A specified bank \(B\) of size \(k\) works after any fixed removal of \(e\) rows iff every nonconstant mode has at most \(k-e-1\) surviving weights in \(B\). The eight- and eleven-weight lists above have maxima exactly 6 and 8 respectively, checked against all 65,280 nonconstant \(b\ne0\) modes. This does not assert independence conditioned on erasure choices that depend on the random row values.

For a uniform random \(k\)-subset, the expected number of modes that could survive deletion of \(e\) rows is
\[
 255\sum_{a=0}^{255}\ \sum_{j=k-e}^{k}
      \frac{\binom{|S_a|}{j}\binom{255-|S_a|}{k-j}}{\binom{255}{k}} .
\]
This follows by hypergeometric sampling separately for each mode, with no independence assumption. Markov bounds the probability that the bank is not erasure-safe. In particular for \(e=0\), the expression is 0.44484428 at \(k=9\) and 0.01019347 at \(k=12\). For \(e=1,k=15\) it is 0.00980519, giving an additional high-probability design guarantee. The small explicit banks above are not obtained by rounding these sufficient bounds.

## Reproducible exact support and layout checks

```js

function nim(a,b,n=8){
 if(n===1)return a&b;const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h;
 const bd=nim(B,D,h);
 return (nim(A,C,h)^nim(1<<(h-1),bd,h))|((nim(A,D,h)^nim(B,C,h)^bd)<<h);
}
const N=256,pa=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const R=x=>(((x<<1)|(x>>7))&255)^(x|((x>>1)|((x&1)<<7)));
const F=Array.from({length:N},(_,b)=>{
 const v=Int16Array.from({length:N},(_,x)=>pa(b&R(x))?-1:1);
 for(let j=1;j<N;j*=2)for(let k=0;k<N;k+=2*j)for(let i=k;i<k+j;i++){
  const a=v[i],b=v[i+j];v[i]=a+b;v[i+j]=a-b;
 }
 return v;
});
const W=Array.from({length:255},(_,i)=>i+1);
const T=[null,...W.map(w=>Array.from({length:N},(_,x)=>{
 let y=0;for(let i=0;i<8;i++)y|=pa(x&nim(w,1<<i))<<i;return y;
}))];
const occ=(w,a,b)=>Number(F[T[w][b]][T[w][a]]!==0);
const sizes=Array.from({length:N},(_,a)=>W.reduce((t,w)=>t+occ(w,a,1),0));
if(sizes.reduce((s,x)=>s+x,0)!==17280||sizes[2]!==101||
   sizes.filter(x=>x>=101).length!==1)throw Error("orbit census");
for(const [B,m] of [
 [[11,51,76,79,100,116,191,234],6],
 [[35,36,61,84,91,129,142,188,189,192,247],8]
]){
 let top=0;
 for(let b=1;b<N;b++)for(let a=0;a<N;a++)top=Math.max(top,B.reduce((n,w)=>n+occ(w,a,b),0));
 if(top!==m)throw Error("erasure certificate");
}
function choose(n,k){if(k<0||k>n)return 0;let r=1;for(let i=0;i<k;i++)r=r*(n-i)/(i+1);return r;}
function bound(k,e){
 let z=0;
 for(const s of sizes)for(let j=k-e;j<=k;j++)z+=choose(s,j)*choose(255-s,k-j);
 return 255*z/choose(255,k);
}
if(Math.abs(bound(9,0)-0.444844283392875)>1e-12 ||
   Math.abs(bound(12,0)-0.01019346627209338)>1e-12 ||
   Math.abs(bound(15,1)-0.009805187420377743)>1e-12)throw Error("bounds");

```

The source's width-eight minimum six and the constructions here give ranges 7–8 installed weights for one deletion and 8–11 for two. The width-sixteen original-weight deletion frontier is a different finite universe.
