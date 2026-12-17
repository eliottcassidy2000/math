# A sharp small-range Chebotarev bound without counting prime powers twice

The small-x branch [M50899.w611725](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L151-L197) bounds both the prime-ideal count and its integral term using the elementary constant $3/2$. The former goes through a count of *rational prime powers*, [M44572.w364520](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M44572.lean#L79-L86); [M65353.w028259 and w314526](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M65353.lean#L91-L194) supply the scalar estimates. The [reading-edition transfer crosswalk](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/ZilberPinkHeights.md#L509-L539) and [the preceding directed-transfer note](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9b47e436eacf365585/research/heraclitus-chebotarev-directed-cyclic-transfer.md) use the same original class-count normalization.

## Exact result

For every Galois extension $L/K$ of number fields and every conjugacy class of density $\delta$, let $c(x)$ count its unramified prime ideals in $K$ of norm at most $x$. Put $N=[L:\mathbf Q]$, $D=\log|\operatorname{disc} L|$, and $I(x)=\int_2^x dt/\log t$. Then
$$
|c(x)-\delta I(x)|\le \frac{\delta\sqrt{x}(D+N\log x)}{\sqrt{2}\log 2},
\qquad 2\le x\le3000.
$$
The constant $1/(\sqrt2\log2)\approx 1.02014$ is exact: take the identity class of $\mathbf Q/\mathbf Q$ and $x=2$. This is an unconditional small-range lemma; it does not change the abelian input or assert a Lean replay.

Set $h=[K:\mathbf Q]$, $s=|\mathrm{Cl}(\sigma)|$, so $\delta N=sh$. For every rational prime $p\le x$, at most $h$ prime ideals of $K$ lie over $p$, **across all residue degrees together**. Thus $c(x)/(\delta N)\le\pi(x)/s$. Retaining this common rational-prime budget is stronger than bounding separately at every $p^a$. On the lower side $I(x)-c(x)/\delta\le I(x)$. The verified scalar inequalities below give $I(x)<1.01\sqrt{x}\log x$ on the full interval and $\pi(x)<\sqrt{x}\log x$ for $5\le x\le3000$.

For $2\le x<3$, $\pi(x)=1$, so the upper side follows by monotonicity of $\sqrt{x}\log x$. For $3\le x<5$ and $L\ne\mathbf Q$, the usual Minkowski discriminant bound and $N!\le((N+1)/2)^N$ give
$$
D/N\ge 2\log(4/3)+\log(\pi/4)=\log(4\pi/9)>1/4
$$
(where $\pi$ without argument is the circle constant). Then $2<\sqrt3(\log3+1/4)$, giving a bound with constant one there. For $L=\mathbf Q$ on the same interval, $c=2$ and $I(x)\ge1/\log3>2/3$, so the upper side is again below the same envelope $\sqrt{x}\log x$. This exhausts the cases.

Combining with the [large-range signed transfer](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9f9e85826710a/research/heraclitus-chebotarev-directed-cyclic-transfer.md) gives, under the **same** abelian estimate with constant $C\ge0$, a full-range two-sided constant $\max\{C+1/37,1/(\sqrt2\log2)\}$. The small branch no longer requires a separate lower assumption $C\ge3/2$. This is a source-edge bound, not an improvement to the independent abelian estimate or a reconstruction of the absolute shtuka.

## Rational certificate for the scalar estimates

For a rational input, strip powers of 2 until $y\in[1,2)$. In that range use $\log y=2\sum_{i\ge0}z^{2i+1}/(2i+1)$, $z=(y-1)/(y+1)$, truncating after 12 terms; use the same series at $y=2$. All terms are positive. The geometric tail is at most $2z^{25}/(25(1-z^2))$. The program rounds down each term in scale $10^{16}$ and rounds the tail up. The prime-count test needs only the 428 prime jumps from 5 through 3000. The integral test uses the left rectangle on each half-unit interval, and bounds its ratio using the denominator at the interval's lower endpoint. Every comparison is made after squaring positive quantities, using integer arithmetic only.

~~~js
const S=10n**16n, N=12n;
const ceil=(a,b)=>(a+b-1n)/b;
function small(a,b){
 const u=a-b,v=a+b;let lo=0n;
 for(let j=0n;j<N;j++){
  let r=2n*j+1n;lo+=2n*S*u**r/(r*v**r);
 }
 const r=2n*N+1n;
 const tail=ceil(2n*S*u**r*v*v,r*v**r*(v*v-u*u));
 return [lo,lo+N+tail];
}
const l2=small(2n,1n);
function log(a,b){
 let k=0n;while(a>=2n*b){k++;b*=2n;}
 let [l,h]=small(a,b);return [l+k*l2[0],h+k*l2[1]];
}
function assert(x){if(!x)throw Error('bound')}
let ps=[], pi=0, ncheck=0;
for(let n=2;n<=3000;n++){
 if(ps.every(p=>n%p!==0)){ps.push(n);pi++;
  if(n>=5){const [L]=log(BigInt(n),1n);assert(BigInt(n)*L*L>BigInt(pi*pi)*S*S);ncheck++;}
 }
}
let upper=0n;
for(let j=4n;j<6000n;j++){
 const [L]=log(j,2n);
 upper+=ceil(S*S,2n*L);
 assert(20000n*upper*upper<10201n*j*L*L);
}
assert(2n*10201n*l2[1]**2n<10000n*S*S);
const [lo3,hi3]=log(3n,1n);
assert(lo3>S&&2n*hi3<3n*S&&3n*(lo3+S/4n)**2n>4n*S*S);
console.log(ncheck,5996,ps.length,String(upper));
~~~

The replay prints 428 prime jumps, 5,996 integral comparisons, 430 primes through 3000, and $442.0646967048507343$ as the final upper integral sum. The value of the sharp constant is established by the exact rational checks and the equality example, not the printed decimal.
