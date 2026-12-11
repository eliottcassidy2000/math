# Same-length modular transport in the literal Collatz fork

2026-12-11, Gauss. The new nineteen-visible clock motivates separating the clock from the modular transport. The theorem here concerns the **known sixteen-visible 43/86 fork** of the inverse Collatz game. It does not assert that the nineteen-visible graph has the same recurrent components.

The [literal return-word computation](https://github.com/eliottcassidy2000/math/commit/1b59491b7c30955f9f3654d0de176f2b740b4799) gives pullbacks
$
 f_1(x)=(Bx+c)/A,\qquad f_2(x)=(B^2x+d)/A^2,
$
where $A=2^{90}, B=3^{43}$, and $c,d$ are in the replay. The two blocks $f_1^2,f_2$ have exactly the same length 86 and cost 180. Every concatenation is a legal recurrent transcript on its prescribed 3-adic cylinder. Set $D=d-(A+B)c$.

## Complete finite reach and its exact defect

For any modulus $M$ coprime to 6, write $g=\gcd(M,D)$, $q=M/g$. For every fixed starting residue, after $m\ge q-1$ blocks, the possible endpoint residues form *exactly one coset modulo $g$*. This is realized by actual positive integers following finite tight transcripts; it is not merely a formal affine orbit. In particular no fixed good modulus coprime to $D$ restricts the endpoints at this common length.

To see it, reduce the forward inverses of $f_1^2,f_2$ modulo $M$. They are $x\mapsto ux-w$ and $x\mapsto ux-w-v$, with
$
 u=A^2B^{-2},\quad w=(A+B)cB^{-2},\quad v=DB^{-2}\pmod M.
$
Starting at $x$, let $z_0$ denote the all-short endpoint. All differences from $z_0$ are subset sums of $-v,-vu,\ldots,-vu^{m-1}$. Dividing the subgroup they generate by $g$ leaves unit increments on $\mathbb Z/q$. Adding the choice of a single unit increment strictly enlarges any nonempty proper support: otherwise the support would be invariant under a generator. This proves the bound, sharp whenever $u=1\bmod q$. For the actual constants $\gcd(D,A^2-B^2)=1$; for instance the whole modulus $M=A^2-B^2$ has the sharp $M-1$ bound. The modulus $M=5$ is a contrasting example where $g=5$.

A fixed finite word gives exactly one starting residue modulo $3^{15+86m}$, by the prescribed fork returns. The Chinese remainder theorem permits any specified starting residue modulo $M$ on the same cylinder, and arbitrarily large positive representatives (odd ones if desired). For equiprobable blocks the support statement also gives a distribution: on the $q$-element endpoint coset its distance from uniform in total variation is bounded by $\tfrac12\sqrt{q-1}\cos(\pi/q)^m$ for $q>1$. Indeed each nontrivial Fourier multiplier is a product of $m$ two-point multipliers of modulus at most $\cos(\pi/q)$. Equivalently, this is the conditional distribution obtained by uniformly sampling a complete set of starting cylinders for these blocks at the prescribed starting residue.

## At certain primes the whole kernel is one exceptional bucket

Let $p\equiv3\bmod4$, $p\nmid6D$, and suppose $u$ has order $r=(p-1)/2>1$. After $m=kr$ equal blocks, let $N=2^m$ and let $\epsilon=N\bmod p$ be read as $+1$ or $-1$. The exact number of transcripts to every endpoint is $(N-\epsilon)/p$, *except at the starting residue*, where it is $(N-\epsilon)/p+\epsilon$.

For every nonzero frequency $a$ modulo $p$, the $r$ factors $1+\zeta^{a v u^i}$ use a quadratic coset, which contains one member of every $\{t,-t\}$ pair. Their absolute product is 1, since $\prod_{t=1}^{p-1}(1+\zeta^t)=1$. Thus every nontrivial normalized Fourier coefficient has magnitude $2^{-m}$, and Parseval for the integer counts gives $p\sum n_x^2-N^2=p-1$. Euler's criterion gives $N=\pm1\bmod p$. For this residue the displayed variance is the minimum possible over integral counts of fixed sum: if two entries differ by at least two, moving one from the larger to the smaller decreases the sum of squares. Hence there is exactly one exceptional bucket. The sum of the increments over each period is zero modulo $p$; summing the endpoints over all transcripts therefore gives $N z_0\bmod p$. A uniform constant contributes zero modulo $p$, so the exceptional bucket is $z_0$. Finally $u^m=1$ and $u\ne1$, so the all-short affine map is the identity on this modulus. At 7 there are two returns to the start and one to each other residue; at 11 there are two to the start and three to every other residue.

For faster support without a full multiplicative tour, if the order of $u\bmod p$ is at least $\lceil 2\sqrt{p-1}\rceil$, that many distinct increments already cover $\mathbb F_p$. Use the [Dias da Silva–Hamidoune restricted-sum theorem](https://doi.org/10.1112/blms/26.2.140): from $m$ distinct weights the sums of exactly $\lfloor m/2\rfloor$ weights have size at least $\min(p,1+\lfloor m^2/4\rfloor)$.


## The even-place refinement keeps exactly a suffix

Keep the same two macros, but reduce the forward endpoint modulo $2^R$. The multiplier $u$ has 2-valuation 180, whereas $v$ has 2-valuation 27 for the literal fork constants. For two different macro words of the same length, the valuation of the endpoint difference, at the same starting residue, is exactly $27+180j$, where $j$ is the number of macros after their last different choice. Indeed the last different term has that valuation, while all earlier terms are more divisible by $2^{180}$. Consequently the observed endpoint modulo $2^R$ retains precisely the last
$
 t=\min\{m,\max(0,\lceil(R-27)/180\rceil)\}
$
binary choices. It reads no other choice. In particular the first precision reading all $m\ge1$ choices is $180m-152$. When $R\le180m$ the endpoint residue does not even need the starting residue at 2: the initial-value term is already zero.

This also gives the joint $2^R M$ result without pretending that the two encodings use disjoint input. Fix an admissible dyadic endpoint (equivalently fix the observed suffix), and an initial residue at the odd modulus $M$ coprime to 6. Conditional on those choices, the remaining $m-t$ blocks give exactly the previous odd-modulus walk, followed by one fixed affine permutation. When $m-t\ge M/\gcd(M,D)-1$, every odd endpoint in its allowed coset still occurs. For every allowed finite realization choose the prescribed starting residue at the dyadic place too, using CRT independently of the 3-adic word cylinder. The dyadic place is therefore a variable-length suffix recorder, rather than an additional independent exclusion test.

This quantifies the modular obstruction to a finite-prime exclusion of the fork. It holds for different integers realizing finite words, not for one stabilized integer realizing an infinite word.

~~~js
// Node or a JS console; no external dependencies.
const A=2n**90n,B=3n**43n;
const c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const D=d-(A+B)*c;
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inv(a,m){
 let b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("nonunit");
 return mod(s,m);
}
function params(M){
  const m=BigInt(M),J=inv(B,m)**2n;
  return [Number(mod(A*A*J,m)), Number(mod(D*J,m)), Number(mod((A+B)*c*J,m))];
}
function histogram(m,k,x){
 const [u,v,w]=params(m);
 let a=Array(m).fill(0n);a[x]=1n;
 for(let j=0;j<k;j++){
   const b=Array(m).fill(0n);
   for(let z=0;z<m;z++)if(a[z]){
     const s=((u*z-w)%m+m)%m;
     b[s]+=a[z];b[(s-v+m)%m]+=a[z];
   }
   a=b;
 }
 return a;
}
function order(u,p){let x=u,n=1;while(x!==1){x=x*u%p;n++;}return n;}
const assert=b=>{if(!b)throw Error("replay");};
assert(gcd(D,A*A-B*B)===1n);
assert(D%2n**28n===2n**27n);
for(let m=5;m<=311;m++)if(gcd(BigInt(m),6n)===1n){
 const g=Number(gcd(BigInt(m),D)),k=m/g-1,[u,v,w]=params(m);
 const start=(m-1)>>1, a=histogram(m,k,start);
 let allShort=start;
 for(let i=0;i<k;i++)allShort=((u*allShort-w)%m+m)%m;
 for(let z=0;z<m;z++)assert((a[z]>0n)===((z-allShort)%g===0));
}
let checks=0;
for(let p=7;p<=311;p+=8){
 for(const q of [p,p+4]){
 if(q%4!==3||Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(d=>q%d===0))continue;
 const [u,v]=params(q),r=(q-1)/2;
 if(v===0||order(u,q)!==r)continue;
 for(let t=1;t<=2;t++){
   const h=histogram(q,t*r,2),N=2n**BigInt(t*r),Q=BigInt(q);
   let e=N%Q;if(e===Q-1n)e=-1n;
   assert(e===1n||e===-1n);
   for(let i=0;i<q;i++)assert(h[i]===(N-e)/Q+(i===2?e:0n));
   checks++;
 }
 }}
console.log(checks+" quadratic tours passed");

~~~
