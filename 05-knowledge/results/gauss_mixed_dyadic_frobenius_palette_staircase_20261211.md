# A mixed 2-adic Frobenius staircase: max chart width, sum of palette sizes

[Euler's equal-depth staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1797008384857109) puts every torsion prime at the same antipodal 2-depth. [Shannon's concurrent calculation](https://github.com/eliottcassidy2000/math/blob/4bfc428c5b6728c3eab7921aeda89b223f6ae031/05-knowledge/results/shannon_elliptic_mixed_dyadic_frobenius_minimal_palettes_20261211.md) independently gives the same staircase and example; [Kaczynski's selector proof](https://github.com/eliottcassidy2000/math/blob/aff9f15ce521795bf3a139286a542020d8c95dae/05-knowledge/results/kaczynski_heterogeneous_antipodal_elliptic_clock_staircase_20261211.md) adds a direct equivariant reduction to prime torsion. Different depths do not force taking a separate full bank at each prime. The [three-case seam test](gauss_antipodal_frobenius_even_palette_fermat_split_20261211.md) separates the costs exactly, including mixed directions whose negation is *not* on their original Frobenius orbit.

## Setup and exact formula

Choose odd torsion primes \(\ell_i\), and a unit \(g_i\) of exact order \(2^{a_i}\) in \(\mathbb F_{\ell_i}^\times\) (allow \(a_i=0\) and \(g_i=1\)). Choose \(p\equiv3\bmod4\) prime with \(-p\equiv g_i\bmod\ell_i\) by CRT and Dirichlet. On \(y^2=x^3-x\) over \(\mathbb F_{p^2}\), Frobenius A is \([-p]\). Work on any mixed product of positive \(\ell_i\)-power depths, with direction doubling D. After a base extension of degree e over this square field put
\[
 b_i=\max(a_i-v_2(e),0),\quad M=2^{\max_i b_i},
 \qquad \mathrm{bad}(i)=[v_2(\operatorname{ord}_{\ell_i}(2))\ne1].
\]
For \(b=0,1\), put \(w_b=0\) if that class is absent; put \(w_b=2\) if present with no bad prime, and \(w_b=4\) otherwise. Then:
\[
\begin{aligned}
 \text{minimum moving binary charts}
   &=M\cdot\left(1+\mathbf1_{\exists i:b_i\le1,\ \mathrm{bad}(i)}\right),\\
 \text{minimum abstract reversal states}
   &= w_0+w_1+
          \sum_{\substack{b\ge2\\b\ \mathrm{occurs}}}2^b .
\end{aligned}
\]
Both minima can be attained simultaneously: the abstract states can be chosen as a subset of the sign vectors of an optimal binary bank. The least extension admitting an invariant binary pair is \(2^{\max_i a_i}\).

## Pure directions force the lower bounds

On a prime-depth direction class b, the A-orbit has length \(2^b\). For \(b>0\) its halfway return is negation. A compatible chart coordinate cycle must therefore have length divisible by \(2^b\); applying the maximal pure class forces *every* coordinate cycle to have length divisible by M. An abstract state on the pure class must lie in an exact cycle of length \(2^b\), with reversal the half-turn. These classes cannot share colour states.

At b=1, a single chart cycle supplies just two possible sign states at this pure direction; at b=0 it also supplies just two, now stationary. With two states there is only alternation. On a pure direction alternation works precisely if the doubling order has 2-adic valuation one. For b=0 this says that doubling's halfway point is negation and the halfway exponent is odd. For b=1 it says that the length modulo negation is odd and the closing Frobenius power is odd; if the doubling order is odd, the closing power is even, and if divisible by four, the length modulo negation is even. Therefore a bad low class forces two coordinate cycles and four colour states in that class. A pure direction of maximal positive class also bars invariant binary charts until the extension has killed that 2-part.

## Why mixed depths introduce no extra cost

The 2-part of the A-orbit length L at a direction is \(2^b\), for the largest class b present in its nonzero components. Odd factors from higher principal units do not change this. Negation is an A-power exactly when all participating components have the *same positive* class: its exponent must have valuation exactly \(b_i-1\) for each, and the odd factors can be accommodated by an odd common multiple. There are three regimes.

* All participating classes are equal to b≥2. The half-turn constraint leaves at least four sign words from a cycle of length M (the effective period is \(2^b\)), or \(2^b\) abstract states. A blind direction \(Dv=A^sv\) cannot have \(2^b\mid s\), since reduction of any nonzero component would give \(2=1\). Exact-period colours therefore detect it.
* The participating class is uniformly 0 or uniformly 1. If there is a bad prime in the class, four available states deal with every visible seam. For a blind seam the only possible low-class case is \(b=1,\ell=3\), and s is odd. If there are no bad primes, the order of D on every such direction has 2-part 2 and its odd half-power acts as negation simultaneously. This gives exactly the successful two-state closing parity, at every depth.
* Different classes participate. Their maximal class is positive, and negation is not an A-power, so there is no half-turn restriction on a single A-orbit. If b≥2 its largest abstract cycle already gives four allowed colours; if b=1 the available stationary and moving classes together give four. On the chart bank a single length-M cycle has at least four states fixed by \(\tau^L\). Any blind step is detected with a state of period \(2^b\) by the same residue reduction. All other seams use the three-case test, including the case where negation lies halfway around the quotient of A-orbits.

For the simultaneous attainment statement, embed a length-\(2^b\) abstract antipodal orbit by taking a binary circular word of that period with its half-shift equal to its complement, repeated to length M on each coordinate cycle. At b≥2 one such orbit suffices. For b=1, one alternating sign word gives the two-state cycle, and when two coordinate cycles are present the relative phase gives a second disjoint orbit. At b=0 choose two or four constant-on-each-cycle states as required. All colours then have their specified Frobenius and reversal actions inside the same optimal chart bank. After an extension with all b_i=0, the pair of constant chart coordinates works; before that, a pure antipodal class obstructs invariance. This proves the field degree.

## A concrete mixed staircase

For p=1783 the curve above has 1784 points over \(\mathbb F_p\); on the 3-, 5-, and 17-primary torsion over \(\mathbb F_{p^2}\) its Frobenius is 2 modulo each prime. Thus the initial depths are 1, 2, 3. At extension degrees 1, 2, 4, 8 the exact costs are:

| Degree | Moving charts | Abstract states |
|---:|---:|---:|
|1|8|14|
|2|8|10|
|4|4|8|
|8|2|4|

The first extension lowers the colour budget without lowering the chart budget. The five known Fermat primes similarly give initial depth classes 1 through 5 if the same construction is imposed at all five: initial moving cost 32, palette cost 62, invariant-pair extension degree 32. These are finite torsion signatures, not a Fermat-prime exclusion or an absolute shtuka.

The replay verifies the curve trace and every transport constraint in both types of realization at all four indicated extension degrees on \(E[255]\): 520,192 direction checks. The sign-vector constructor in the replay uses ordinary greedy colours and need not choose the optimal abstract subset; the embedding above provides the simultaneous optimum.

~~~js
const p=1783,n=255,N=n*n,mod=(x,d)=>(x%d+d)%d;
if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))throw Error("prime");
const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
let points=1;for(let x=0;x<p;x++){let a=mod(x*x*x-x,p);points+=a===0?1:sq.has(a)?2:0}
if(points!==p+1)throw Error("trace");
const v=(x,y)=>mod(x,n)+n*mod(y,n), D=z=>v(2*(z%n),2*Math.floor(z/n)), neg=z=>v(-(z%n),-Math.floor(z/n));
function run(j,count,tau,rev){
 let g=2;for(let u=0;u<j;u++)g=g*g%n;
 const A=z=>v(g*(z%n),g*Math.floor(z/n)), label=new Int32Array(N).fill(-1),ph=new Int32Array(N),size=new Int32Array(N);
 for(let x=1;x<N;x++)if(label[x]<0){let z=x,i=0;do{label[z]=x;ph[z]=i++;z=A(z)}while(z!==x);size[x]=i}
 const out=new Int16Array(N).fill(-1),sig=[0,0,0],allowed=new Map();
 const pow=(c,e)=>{while(e--)c=tau(c);return c};
 for(let x=1;x<N;x++)if(out[x]<0){
  let roots=[x],z=D(x);
  while(label[z]!==label[x]){roots.push(z);z=D(z)}
  let L=size[label[x]],s=mod(ph[z]-ph[x],L),k=roots.length,b=roots.findIndex(r=>label[r]===label[neg(x)]),a=0;
  if(b===0)sig[1]++;
  else if(b<0)sig[0]++;
  else {if(b*2!==k)throw Error("half index");k=b;a=mod(ph[neg(x)]-ph[roots[k]],L);sig[2]++}
  let key=L+":"+(b===0), S=allowed.get(key);
  if(!S){S=Array.from({length:count},(_,i)=>i).filter(i=>pow(i,L)===i&&(b!==0||pow(i,L/2)===rev(i)));allowed.set(key,S)}
  const T=c=>b>0?pow(rev(c),mod(-a,L)):pow(c,s);
  let col=[];
  for(let c of S){
   col=[c];
   for(let i=1;i<k;i++){let y=S.find(t=>t!==col[i-1]&&(i+1!==k||t!==T(c)));if(y===undefined)break;col.push(y)}
   if(col.length===k&&col[k-1]!==T(c))break;
  }
  if(col.length!==k||col[k-1]===T(col[0]))throw Error("colouring");
  for(let i=0;i<k;i++){let y=roots[i],c=col[i];do{out[y]=c;out[neg(y)]=rev(c);y=A(y);c=tau(c)}while(y!==roots[i])}
 }
 for(let z=1;z<N;z++)if(out[z]<0||out[D(z)]===out[z]||out[A(z)]!==tau(out[z])||out[neg(z)]!==rev(out[z]))throw Error("edges");
 return {sig,used:new Set(out.slice(1)).size};
}
let out=[];
for(let j=0;j<=3;j++){
 let M=2**(3-j),bits=[8,8,4,2][j],L=[[2,4,8],[2,2,2,4],[2,2,2,2],[2,2]][j];
 // First block is fixed by tau but exchanged in pairs by reversal after nonzero extension.
 let T=[],R=[],start=0;
 for(let i=0;i<L.length;i++){let m=L[i],fixed=j>0&&i<(j===1?1:2);
  for(let k=0;k<m;k++){T.push(start+(fixed?k:(k+1)%m));R.push(start+(k+m/2)%m)}start+=m}
 const perm=z=>{let q=0;for(let k=0;k<bits;k+=M){let a=(z>>k)&((1<<M)-1);q|=(((a<<1)&((1<<M)-1))|(a>>(M-1)))<<k}return q};
 out.push({j,binary:run(j,1<<bits,perm,z=>z^((1<<bits)-1)),abstract:run(j,start,z=>T[z],z=>R[z])});
}
console.log({points,n,directions:8*(N-1),out});
~~~
