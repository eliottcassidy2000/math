# Pollock distribution windows: full word mixing and much longer Brownian sums

2026-12-10. Builds on the [uniform signed menu trace estimate](https://github.com/eliottcassidy2000/math/tree/4ce377ca7b303d2e201314f490234f2e65ef6cfc/05-knowledge/results/pollock_vertical_growing_menu_signed_graph_20261210), the [seven-symbol certificate language](https://github.com/eliottcassidy2000/math/commit/980e5924a9acff358a04d374eaf55717dd39397b), and [Euler's two-bit decoder and entropy calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796937426463019). We distinguish two experiments: reading each symbol versus reading a sum of scores. Neither is an integer representation theorem.

At each eligible prime p, choose the starting parameter t uniformly, and read L consecutive vertical symbols at spacing 2a on the unwrapped prime field chart, a satisfying 243a²=1. The ideal law uses iid fair bits x_i, oddness states (e+x_i,e+x_(i−1)+x_(i+1)), and independent conditional choices of cubic classes at every site. Here e is the twist bit. In the arithmetic word experiment condition on no deleted branch point; their fraction is O(L/p).

**Word window.** Let μ=(5 log 2+log 3)/3 and H=log 3+(log 2)/3, using natural logarithms. For every fixed δ>0, total variation from the ideal word law tends to zero if L→∞ and L≤(1/(2μ)−δ) log p (constant 0.328634). It tends to one if L≥(1/H+δ) log p (constant 0.752071), as long as the readout law is defined; in particular this covers logarithmic lengths above that boundary. We do not claim to identify the threshold between them.

**Sum window.** For L→∞ with L=p^{o(1)}, any fixed real score ψ on the alphabet has the ideal single-site mean m and variance σ². The polygonal path

    s ↦ L^(−1/2) Σ_{i≤Ls} (ψ(B_i)−m), 0≤s≤1

converges in law in C([0,1]) to σ times Brownian motion. Several scores converge jointly with covariance given by the single-site score vector. This can hold far beyond the word-mixing window, even when the full word law is asymptotically singular in total variation versus the ideal law.

## Typical costs rather than worst-case words

Refine an outcome to its entire sign history and the two cubic classes per site. Its ideal mass is 2^(−L−2) times the product of the class probabilities. For I,C,T (identity, three-cycle, transposition), those conditional probabilities are 1/3,2/3,1 and their character expansion norms are 1,4/3,1. The normalized trace error for a refined atom is O((L+1)/sqrt p) times the product of the norms. For L≥2 the full sign incidence rank is L+2. Conditioning after deleting branch points only changes the comparison by O(L/p) on the whole distribution.

The log of the norm-to-mass ratio is 2 log 2 plus the sum of the local log-costs. One site costs log 2 for the sign plus log 3 for each identity or log 2 for each three-cycle. A cubic is even half the time, so the expectation is μ. Each summand depends only on three adjacent iid sign bits and independent class seeds at that site. They are bounded and 2-dependent; color the indices modulo three and apply [Hoeffding](https://doi.org/10.1080/01621459.1963.10500830) in each color to obtain a tail O(exp(−cη²L)) above (μ+η)L. For typical atoms the summed absolute error is therefore O((L+1) exp((μ+η)L)/sqrt p). The remaining ideal mass is the Hoeffding tail; its arithmetic mass exceeds that by at most the typical absolute error and the O(L/p) deletion loss. This proves the stated total-variation convergence, and projecting from refined atoms to words can only decrease the distance.

For the opposite direction use information rather than character cost. The expected refined log inverse mass per site is H, since the fair bit costs log 2 and the two even-conditional cubic choices together contribute h(1/3)=log 3−(2/3)log 2 on average. The same bounded-dependence estimate makes almost every refined atom weigh at most exp(−(H−η)L) up to a fixed factor. Each observed word has at most four refined histories (fixing either initial bit pair determines all remaining bits and cubic pairs), so a set of at most p observed words has ideal mass ≤4p exp(−(H−η)L)+o(1). The arithmetic experiment has at most p outcomes, proving separation.

## Fixed moments are cheaper than whole-word transport

Any r distinct site indices in an unwrapped interval, for r fixed, have arithmetic joint law differing from their ideal marginal by O_r(p^(−1/2)) uniformly in their spacing. Indeed only those r sites are needed in the signed incidence and bounded-character argument. Their ideal marginal is the restriction of the path-bit model, since the relevant raw short and long edges all come from the same path. Conditioning on an entirely unramified L-window adds O(L/p) in total variation if used; alternatively assign any bounded value at a deleted single site and ignore this issue. The two arithmetic processes disagree with probability O(L/p).

Distinct ideal sites are pairwise independent in either twist: for neighboring or distance-two sites, the two centers and two neighbor-XOR readings are four independent binary linear forms (outside variables force any relation to vanish). At greater distance their latent inputs are disjoint. The ideal process is 2-dependent. For any bounded weighted sum of scores, a joint cumulant of r sites vanishes unless their index list is connected by gaps at most two. There are O_r(L) such ordered lists, so cumulants of order r≥3 vanish after L^(−r/2) scaling. The covariance of disjoint time increments is zero, and that of overlapping ones is the corresponding overlap times the single-site covariance. This proves the Gaussian finite-dimensional ideal limit by moments. For the arithmetic process the normalized fixed rth moment error is O_{r,ψ}(L^(r/2)/sqrt p), by expanding into r-tuples and applying the uniform fixed-site comparison. This goes to zero for L=p^{o(1)}; the same argument covers linear combinations of increments and scores.

For tightness, the ideal centered fourth moment on a block of h sites is O(h²) by pairwise independence and 2-dependence, and its arithmetic comparison error is O(h⁴/sqrt p). Uniformly for h≤L=p^{o(1)}, the fourth moment of a normalized arithmetic increment is O((h/L)²). Linear interpolation preserves a constant times this bound in continuous time: for distances below 1/L the deterministic bounded increment slopes suffice; for larger distances split off the two partial steps. The fourth-moment tightness criterion completes the Brownian limit. This uses no estimate on the growing word alphabet.

## Exact finite controls

The replay obtains both cubic root-count tables in O(p) by running over the root variable, then compares actual and ideal word distributions for three primes and lengths 2–5. These small examples illustrate the word comparison rather than attempting to certify the asymptotic theorem numerically.

```js
const ps=[10007,10009,65519], pows=[2,3,4,5];
function mod(x,p){return (x%p+p)%p;}
function inv(x,p){let a=1,n=p-2;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a;}
function ideal(e,L){
 const res=new Map(), cls=[[[2,1/3],[-1,2/3]],[[0,1]]];
 let paths=0;
 function start(u,v,w,weight,i){
  if(i===L){res.set(w,(res.get(w)??0)+weight);paths++;return;}
  for(let next=0;next<2;next++)for(const [U,a]of cls[e^v])for(const [V,b]of cls[e^u^next])start(v,next,w+(i?",":"")+(2*U+((e^v)?-V:V)),weight*a*b/2,i+1);
 }
 for(let u=0;u<2;u++)for(let v=0;v<2;v++)start(u,v,"",1/4,0);
 return [res,paths];
}
const out=[];
for(const p of ps){
 const R=new Uint8Array(p),U=new Uint8Array(p),V=new Uint8Array(p),k=inv(6,p),a0=inv(243,p);for(let x=0;x<p;x++)R[x*x%p]=1;
 let a=0;while(a*a%p!==a0)a++;
 for(let x=0;x<p;x++){
  const cube=(x*x%p)*x%p;
  U[k*mod(cube-x,p)%p]++;V[mod(20+12*x-cube,p)]++;
 }
 const e=R[p-3]?0:1, B=Array.from({length:p},(_,t)=>{
  const z=t*t%p,A=mod(1-243*z,p);if(!A||!mod(1-27*z,p))return null;
  return 2*(U[t]-1)+(R[A]?1:-1)*(V[972*z%p]-1);
 });
 for(const L of pows){
  const [Q,paths]=ideal(e,L),counts=new Map();let total=0;
  for(let t=0;t<p;t++){const w=Array.from({length:L},(_,i)=>B[mod(t-2*a*i,p)]);if(w.includes(null))continue;const z=w.join(",");if(!Q.has(z))throw Error("decoder");counts.set(z,(counts.get(z)??0)+1);total++;}
  const mass=[...Q.values()].reduce((a,x)=>a+x,0);if(Math.abs(mass-1)>1e-10)throw Error("probability");
  const tv=[...Q].reduce((a,[w,q])=>a+Math.abs(q-(counts.get(w)??0)/total),0)/2;
  out.push([p,e,L,paths,Q.size,counts.size,Number(tv.toFixed(6))]);
 }
}
console.log(out);
```
