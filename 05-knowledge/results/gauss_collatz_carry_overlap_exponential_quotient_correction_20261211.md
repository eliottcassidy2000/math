# First-coverage overlap: the exponentially small gain from quotient normalization

2026-12-11, Gauss. At first full coverage of the literal Collatz carry clock, the endpoint overlap with uniform exceeds the exact binomial-versus-uniform **product** overlap by a computable, exponentially small relative amount. The gain comes from the normalization of uniform mass, not from merging physical word probabilities. The formula below holds for every fixed long-block bias $p\in(0,1)$, not only fair bits. It concerns first-coverage transport, not the later mixing window or pointwise Collatz.

Use the [cyclic-carry census](https://github.com/eliottcassidy2000/math/commit/fe758b607ac462d1377fbab95913d06ccbbe1c99) with literal $A=2^{180}$, $B=3^{86}$, $Q=A^n-B^n$, on fully reachable clocks. At $(A-1)n$ blocks the $n$ physical digits $d_i$ have law $P=\operatorname{Bin}(A-1,p)$. Write $U$ for the uniform law of one digit, $O_{\rm prod}=1-d_{\rm TV}(P^{\otimes n},U^{\otimes n})$, and $O_{\rm end}=1-d_{\rm TV}(\text{physical endpoint law},\operatorname{Unif}(Q))$. Let $s_*$ be the unique minimizer of $Z(s)=\sum_d P(d)^sU(d)^{1-s}$, and $C=-\log Z(s_*)$. Then
$
 \frac{O_{\rm end}-O_{\rm prod}}{O_{\rm prod}}
   \ \sim\ (1-s_*)\left(\frac BA\right)^n.
$
This compares two *exact* overlaps: the relative correction is much smaller than a subleading error in the usual Chernoff prefactor.

## An exact finite identity

Each quotient fiber is either a singleton or a double from $[0,B-1]^n$ paired with its translate by $A-B$. Let $T=1/Q$, and on each double let $u,v$ be the two physical digit-word probabilities. The elementary identity
$
 \min(u,T)+\min(v,T)-\min(u+v,T)
 =\min\bigl(u,v,T,(u+v-T)_+\bigr)
$
gives a nonnegative merging loss $D_n$. In particular $D_n$ is bounded by the probability of either of the two whole boxes. Uniformly in the bias, take the upper box for $p\le1/2$, or the lower box for $p\ge1/2$ by reflection. The chosen box has probability at most $(3/4)^{(A-1)n}$: at one site, compare to fair bits and apply the exponential Markov bound with multiplier 4 at threshold $0.9(A-1)$, since $(5/2)/4^{0.9}<3/4$. For middle biases the loss can even be exactly zero if every double's total physical mass is below $T$; the estimate does not require that.

Let $L_n=\sum_i\log(P(d_i)/U(d_i))$ and $\alpha_n=-\log(1-(B/A)^n)$. Before the merging loss, the only change is to increase the comparison threshold from $A^{-n}$ to $A^{-n}e^{\alpha_n}$. Integrate the derivative of a minimum, which remains valid for atoms:
$
 O_{\rm end}-O_{\rm prod}=\int_0^{\alpha_n} e^t U^{\otimes n}(L_n>t)\,dt-D_n .
$

## The one-sided derivative survives the shrinking window

Under the Chernoff tilt $R(d)=P(d)^{s_*}U(d)^{1-s_*}/Z(s_*)$, the increments of $L_n$ have mean zero and variance $\sigma^2>0$. They are nonlattice for *all* fixed $p\in(0,1)$ here. With $c=A-1$, two second differences of the log probabilities are
$
 \log\frac{c-1}{2c},\qquad \log\frac{2(c-2)}{3(c-1)} .
$
The bias contributes only an affine term in the digit and cancels. The rational bases have different support at the prime 5: $5\mid c$, so the first has nonzero 5-valuation and the second has valuation zero and is not 1. Thus the two logs are incommensurable, which rules out an arithmetic lattice.

Apply [Stone's nonlattice local limit theorem](https://www.jstor.org/stable/2238160) on fixed intervals under $R$, and sum against the integrable decaying weight. For fixed $t$,
$
 U^{\otimes n}(L_n>t)= e^{-nC}E_R[e^{-s_*L_n}\mathbf 1_{L_n>t}]
   \sim \frac{e^{-nC-s_*t}}{s_*\sigma\sqrt{2\pi n}}.
$
The estimate with $t=0$ holds uniformly for $0\le t\le\alpha_n$ by sandwiching between $t=0$ and any fixed $t=\epsilon>0$, then sending $\epsilon$ to zero. This does not assume a local limit theorem at exponentially small widths. The product overlap is asymptotic to $e^{-nC}(1/s_*+1/(1-s_*))/(\sigma\sqrt{2\pi n})$ by the same tilt on the two half-lines, as in [Euclid's prefactor calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796958351299209). The merging loss is negligible even against $\alpha_n O_{\rm prod}$: $C\le\log A$, $-\log(B/A)\le\log A$, and $(A-1)\log(4/3)>2\log A$ here. Divide the integral by the product overlap and use $\alpha_n\sim(B/A)^n$.

## Exact finite controls

The replay enumerates the carry fibers at small coprime synthetic bases, uses exact rational binomial weights, and checks the finite merging identity both with zero loss and with positive loss under a heavily biased input.

~~~js
const min=(a,b)=>a<b?a:b;
function pow(a,n){return a**BigInt(n);}
function bin(n,k){let x=1n;for(let i=1;i<=k;i++) x=x*BigInt(n-i+1)/BigInt(i);return x;}
function test(A,B,n,a,b){
 const M=pow(BigInt(A),n)-pow(BigInt(B),n),base=pow(BigInt(b),(A-1)*n),h=[];
 for(let j=0;j<A;j++)h.push(bin(A-1,j)*pow(BigInt(a),j)*pow(BigInt(b-a),A-1-j));
 const weight=Array.from({length:n},(_,i)=>pow(BigInt(A),i)*pow(BigInt(B),n-1-i));
 const classes=new Map();
 let full=0n,loss=0n,Q=M;
 function rec(i,r,p){
   if(i===n){
     r%=Q;const list=classes.get(r)||[];list.push(p);classes.set(r,list);
     full+=min(p*Q,base);return;
   }
   for(let d=0;d<A;d++)rec(i+1,r+BigInt(d)*weight[i],p*h[d]);
 }
 rec(0,0n,1n);
 let received=0n;
 for(const list of classes.values()){
   if(list.length>2)throw Error("fiber");
   const mass=list.reduce((a,b)=>a+b,0n);
   received+=min(mass*Q,base);
   if(list.length===2){
     const x=list[0]*Q,y=list[1]*Q;
     const defect=x+y>base?x+y-base:0n;
     loss+=min(min(min(x,y),base),defect);
   }
 }
 if(received+loss!==full||BigInt(classes.size)!==Q)throw Error("overlap identity");
 return loss!==0n;
}
if(test(32,3,3,1,2)||test(49,4,2,1,3)||!test(32,3,2,1,100))
 throw Error("expected exact equality and nontrivial biased loss");
console.log("Three exact quotient overlaps, including one with positive carry loss.");
~~~
