# Exact moving Frobenius palettes from orbit signatures

[Erdős's level-11 example](https://github.com/eliottcassidy2000/math/blob/77e5c58bb6d66f431b89670359efc810e4b1da6e/05-knowledge/results/elliptic_f37_moving_palette_progressions_erdos_20261211.md) has one blind prime line and needs a moving triple plus a fixed chart. A two-number orbit signature gives the exact general read for commuting odd-order actions. It produces elliptic examples with arbitrarily many different obligatory moving cycles and an exact sum-versus-product gap between moving charts and base extension.

## Orbit criterion

Let A and D be commuting permutations of odd order on a finite direction space with a commuting fixed-point-free reversal \(v\mapsto -v\). For the elliptic application A is Frobenius and D doubling on nonzero odd torsion. Require a read to distinguish v and Dv; if D has any fixed direction this is impossible. A colour palette has permutation \(\tau\) and fixed-point-free reversal \(\iota\) commuting with it, and the conditions \(c(Av)=\tau c(v)\), \(c(-v)=\iota c(v)\). Discard unused states so \(\tau\) has odd order.

In each joint \(\langle A,D\rangle\)-orbit record L, the length of an A-orbit, and l, the number of such A-orbits. Use representatives \(v,Dv,\ldots,D^{l-1}v\); write \(D^lv=A^sv\) with s taken modulo L. These signatures do not depend on the representative because the two actions commute. Negation pairs separate joint orbits because those orbits are odd.

* If l=1, exactly the following condition is needed: some cycle length e of \(\tau\) divides L and does not divide s. This is exactly the existence of an allowed state on which \(\tau^s\) moves.
* If l>1, exactly the following condition is needed: at least four states are fixed by \(\tau^L\). In fact l is odd, and with two allowed states \(\tau\) fixes both (its order is odd), so an ordinary odd cycle would have to be two-coloured. Zero allowed states also fails. Reversal pairs the allowed states, so the next size is four. With at least three choices, colour the representatives greedily, prohibiting equality with the previous colour and, at the last one, with \(\tau^s c(v)\). Extend on each A-orbit equivariantly, and on the negative joint orbit by reversal.

A moving bank of \(a\) binary skew charts is the sign-vector version. If coordinate cycles have lengths \(m_1,\ldots,m_z\), a compatible sign vector has \(\sum_i\gcd(m_i,L)\) independent bits at length L. A blind signature l=1 is detectable iff some \(\gcd(m_i,L)\nmid s\). A visible signature l>1 needs \(\sum_i\gcd(m_i,L)\ge2\). Thus these finite inequalities give the exact minimum chart count by minimizing the sum of cycle lengths. The exact abstract palette minimum follows by charging two cycles of each used moving length (reversal cannot preserve an odd cycle), and four fixed states if some visible L has no available moving cycle. There is never an advantage to a composite movement length with two different prime divisors: splitting it into its prime-power factors preserves every test and weakly decreases either cost. These are decisions about the inequality read, not about making D act by reversal in a single chart.

## An elliptic realization with two or more independent mandatory clocks

Let \(r_1,\ldots,r_z\) be distinct odd primes. For each choose an odd prime \(\ell_i\mid 2^{r_i}-1\); the order of 2 is exactly \(r_i\), and the \(\ell_i\)'s are distinct. By Dirichlet choose a prime \(q>3\) congruent to 2 modulo their product. Over \(\mathbb F_q\) choose an elliptic curve of trace 3, which exists by [Waterhouse's ordinary existence theorem, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17). Then the Frobenius polynomial \(X^2-3X+q\) is \((X-1)(X-2)\) modulo every \(\ell_i\). The two roots lift separately to integral eigenlines at all depths. Their orders, and doubling's order, are odd, because the only extra factors after reduction are powers of the odd torsion prime.

On the \(\ell_i\)-torsion 2-line we have D=A and L=r_i, so every \(r_i\) is mandatory as a divisor of a chart cycle, and its pair of exact-length palette cycles is mandatory. If several r_i are served by one chart cycle, their product divides the cycle length and is not smaller than their sum. The Frobenius-fixed 1-line has a visible odd cycle, requiring at least four fixed palette states. It also forces a second chart coordinate cycle, even if just one prime was requested.

Conversely take chart cycles of lengths r_i, plus one fixed chart only when z=1. For a blind direction at arbitrary mixed depths, project a nonzero torsion component down to its prime by scaling. Agreement \(Dv=A^sv\) survives. Its 1-line coordinate must vanish because 2≠1 modulo that prime, and its 2-line coordinate forces \(s\equiv1\bmod r_i\) and \(r_i\mid L\). The chart bank now detects it. Every visible orbit has at least two chart coordinate cycles. The palette can similarly use the pair of length-r_i cycles in each blind sector and four shared fixed states everywhere else.

The minimum numbers are therefore:
\[
 \begin{array}{c|c}
 \text{moving binary charts}&\sum_i r_i+\boldsymbol{1}_{z=1}\\
 \text{abstract reversal states}&2\sum_i r_i+4\\
 \text{degree for an invariant binary pair}&\prod_i r_i .
 \end{array}
\]
For the last line, lower bound follows by testing the prime 2-lines under \(A^e\); if \(e\) is a multiple of all r_i the reduced Frobenius on all lines is identity, so a blind higher direction would contradict its nonzero reduction after scaling. Two invariant charts then suffice by the orbit criterion (two fixed coordinates). All counts apply at every choice of positive prime-power depths. They are statements about finite torsion transport, not an absolute shtuka.

## Small concrete curve and replay

Over F_653, the curve \(y^2=x^3+x+4\) has 651 points by an exact square table. Here \(\ell_1=7,\ell_2=31\) give movement lengths 3 and 5: minimum 8 binary charts, 20 reversal states, base extension degree 15. The replay constructs both optimal moves on all 47,088 nonzero points of its order-217 torsion module, verifying every A step, doubling comparison and reversal independently. It is a module replay using the proved characteristic polynomial and splitting, not a claim to enumerate coordinates in a splitting field of the curve itself.

~~~js
const q=653;
const mod=(x,n)=>(x%n+n)%n, square=new Set(Array.from({length:q},(_,i)=>i*i%q));
if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(i=>q%i===0))throw Error("base not prime");
let points=1;
for(let x=0;x<q;x++){let f=(x*x*x+x+4)%q;points+=f===0?1:square.has(f)?2:0}
if(points!==651||27*16+4===0||(27*16+4)%q===0)throw Error("curve");
const n=217,N=n*n, v=(x,y)=>mod(x,n)+n*mod(y,n),
      A=z=>v(z%n,2*Math.floor(z/n)), D=z=>v(2*(z%n),2*Math.floor(z/n)), neg=z=>v(-(z%n),-Math.floor(z/n));
function rot(z,k){let b=1<<k;return ((z<<1)&(b-1))|(z>>(k-1))}
const chartPerm=z=>rot(z&7,3)|(rot(z>>3,5)<<3);
const chartNeg=z=>z^255;
const palettePerm=z=>z<4?z:z<10?4+3*Math.floor((z-4)/3)+(z-4+1)%3:10+5*Math.floor((z-10)/5)+(z-10+1)%5;
const paletteNeg=z=>z<4?z^1:z<10?z+(z<7?3:-3):z+(z<15?5:-5);
function run(num,tau,rev){
 const out=new Int16Array(N).fill(-1),seen=new Int32Array(N).fill(-1),stride=new Int32Array(N);
 function pow(s,k){for(let j=0;j<k;j++)s=tau(s);return s}
 for(let x=1;x<N;x++)if(seen[x]<0){
  let z=x,j=0;do{seen[z]=x;stride[z]=j++;z=A(z)}while(z!==x);
 }
 let components=0,blind=0;
 for(let x=1;x<N;x++)if(out[x]<0){
  let roots=[x], z=D(x);
  while(seen[z]!==seen[x]){roots.push(z);z=D(z)}
  let L=1;for(let t=A(x);t!==x;t=A(t))L++;
  let s=mod(stride[z]-stride[x],L);
  let allowed=Array.from({length:num},(_,i)=>i).filter(i=>pow(i,L)===i), picks=[];
  if(roots.length===1){picks.push(allowed.find(i=>pow(i,s)!==i));blind++}
  else{
   picks.push(allowed[0]);
   for(let j=1;j<roots.length;j++)picks.push(allowed.find(i=>i!==picks[j-1]&&(j+1!==roots.length||i!==pow(picks[0],s))));
  }
  if(picks.includes(undefined))throw Error("no colour");
  roots.forEach((x,j)=>{let z=x,c=picks[j];do{out[z]=c;out[neg(z)]=rev(c);z=A(z);c=tau(c)}while(z!==x)});
  components++;
 }
 for(let z=1;z<N;z++)if(out[D(z)]===out[z]||out[A(z)]!==tau(out[z])||out[neg(z)]!==rev(out[z]))throw Error("constraint");
 return {components,blind,used:new Set(out.slice(1)).size};
}
console.log({points,directions:N-1,binary:run(256,chartPerm,chartNeg),palette:run(20,palettePerm,paletteNeg)});
~~~
