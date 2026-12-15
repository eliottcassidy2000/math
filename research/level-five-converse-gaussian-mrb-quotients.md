# Level five: a genuine Gaussian–reversal identity and a sharper MRB clock

Read the archive's [size-five Burnside and Poisson comparison](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md) and the [order-60 modular comparison](https://github.com/eliottcassidy2000/math/blob/6d6e1d8d47dd04b3d10d1ae5aaf13f7f3f1b6c58/research/sixty-balanced-psl2-fermat-ray-and-pollock-local-cutoffs.md) first. The new statements below distinguish actual common kernels from coincident peaks, and compare them with both linked sources.

## 1. Odd-dimensional volume is an involution centralizer ratio

Let n=2m+1>=3; let τ have m transpositions and one fixed point. On the n tournament labels, every reversing involution has this type, since two fixed vertices could not have their mutual arc reversed. Write V_n for the Euclidean unit-ball volume, not the shifted factorial weight. Then
```
V_(2m+1)/(2π)^m = 2/(2m+1)!!
                 = |C_(S_(2m+1))(τ)| / |A_(2m+1)|.
```
The first equality is the half-integer Gamma formula. The second is an exact pairing count: pick and order the m pairs, with 2^m choices to flip within them, so the centralizer has size 2^m m!, and |A_n|=n!/2. Equivalently, the normalized odd-ball volume is twice the reciprocal of the conjugacy-class size of the reversing involution. This holds in every odd dimension, not only five.

At n=5 the denominator is 60, literally the order of the A₅ that can act on the five labels and the level-five modular quotient PSL₂(F₅)≅A₅. Its actual centralizer within A₅ has size 4; the figure 8 is the centralizer within S₅. Thus V₅/(2π)²=8/60=2/15. The self-converse count also happens to be 8 at size five, but it is **not** the centralizer count in general. At n=7 the two possible reversing permutation types are (2,2,2,1) and (6,1); no odd cycle of length greater than one can support reversal, and the square has odd order. Their fixed-board counts are 2^12 and 2^4 respectively, giving 2^12/48+2^4/6=88 self-converse classes, against a centralizer of size 48.

There is a direct second use of the level-five quotient, not merely denominators. All automorphisms of a tournament have odd order, since an involution would swap the ends of an arc. Hence every S₅ class yields two A₅ relabeling orbits. A reversing permutation on five labels must be a double transposition and therefore even. So the eight self-converse types lift to sixteen fixed A₅ orbits under converse, and the two nonself-converse pairs lift to four two-cycles. On the labelled boards the ordinary A₅ Burnside sum is 1024+20·16+24·4=1440, while the twisted sum is 15·64=960. Dividing both by 60 gives 24 total, 16 fixed. Consequently the self-converse to converse-pair ratio remains four after the lift. The archived global maximum proof is not re-claimed here. Finally −1/12 enters by the separate modular stabilizer computation: the projective level-five kernel has Euler characteristic 60·(−1/6)=−10. SL₂(Z) has twice the index and half the characteristic. The central extension SL₂(F₅) is not the same as the label group S₅.

## 2. The literal shifted factorial gives an exponentially good MRB clock

For w_n=π^(n/2)/(n−2)! with n>=2, the successive ratio is √π/(n−1), so its maximum is n=3, not five. Normalized weights are exactly Poisson(√π) shifted by two. The actual unit-ball volume V_n peaks at five; its two-step ratio is 2π/(n+2). MRB's individual amplitudes also peak at three (maximize log n/n over the integers). These statements should not be conflated with the tournament maximum.

Put a_n=exp(log n/n)−1 and S_N=∑_(n<=N)(−1)^n a_n. Write C=lim S_N for the [MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf). For M Poisson(λ), set A_λ=E[S_(M+2)]. The archive gives an O(log λ/λ) bound. In fact
```
|A_λ−C| <= K exp(−λ),
limsup_(λ→∞) λ^(-1) log|A_λ−C| = −1.
```
Thus this smoothing is qualitatively faster than a bound obtained by averaging absolute remainders, and no strictly faster exponential rate is possible for this fixed smoothing.

Here is the exact kernel. Put g(t)=−log t−γ, with γ Euler's constant, and f=Σ_(k>=1) g^{*k}/k! on t>0, where * denotes positive-half-line convolution. For every b>0, the series converges in weighted L¹(e^(−bt)dt): the norms of its terms are bounded by ||g||_b^k/k!. Differentiating the Gamma integral gives the Laplace transform of g at s>0 as log s/s, so the transform of f is exp(log s/s)−1. For N>=0 the alternating geometric remainder yields
```
S_N−C = (−1)^N ∫ e^(−(N+1)t) f(t)/(1+e^(−t)) dt.
A_λ−C = e^(−λ) ∫ e^(−3t) f(t)/(1+e^(−t)) exp(−λ e^(−t)) dt.
```
The first formula follows by bounded convergence from finite geometric sums and weighted L¹. The second is Fubini followed by the Poisson generating function at −e^(−t). Taking absolute values only now gives K=exp(||g||_3)−1 as one permissible bound.

For sharpness push the signed integrable measure in the second integral to x=e^(−t)∈[0,1]. Its support meets every neighborhood of zero. Otherwise f has compact support, making its Laplace transform entire, although exp(log s/s)−1 on the positive real axis is flat at −1 as s↓0 and is not constant. If the integral were O(exp(−δλ)) for some δ>0, push further to y=e^(−x). Its k-th moments would then be O(exp(−δk)). Their generating series gives a Cauchy transform analytic across the real interval (exp(−δ),1], with real values there. For clarity, integrating the imaginary part of the Cauchy transform at height ε against any continuous test supported in that interval gives, as ε→0, minus π times its integral against the measure (the Poisson approximate identity). Analyticity and real boundary values force the measure to vanish there, a contradiction. This proves sharpness in limsup, which does not assert a nonoscillating prefactor. At λ=√π the log-weight operator is exact but not a closed form for C.

## 3. The two linked papers give finite-profile controls, not another parameter identity

[Kurz, arXiv:2612.18485](https://arxiv.org/html/2612.18485v1), gives maximum n-cell hull area n+½ floor((n−1)/2) floor(n/2); at n=5 it is 7. A cell-growth replay below recovers 12 free pentominoes, six achiral, so 18 classes if mirror images are distinct. Exactly five free classes have hull area 7, of which three are achiral. This gives a finite no-go against a natural unmarked identification: there are also 12 tournament isomorphism types at order five, but the mirror-to-converse lift would have to identify 18 one-sided pentomino classes with 24 even-relabeling tournament classes, and preserve 6 versus 8 achiral/self-converse types. Equal counts at the coarse level cannot yield that lift. This comparison is separate from the actual Gaussian–centralizer identity.

The [decidable first-order counterexample](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L27-L40) says substantially more than that an isomorphism census is hard: it packages a decidable complete graph theory (also computably universally-existentially axiomatized), diameter three in every model, homomorphisms elementary, and exactly aleph-one countable isomorphism types with no pairwise-distinct perfect family. In particular **all models have the same finite induced-subgraph occurrence and multiplicity profile**. For a finite pattern F and finite k, “at least k distinct injective induced embeddings of F” is a first-order sentence. Completeness fixes its truth for every k; in countable models that determines the finite or countably-infinite multiplicity. The derived profile cannot distinguish the many global types even if every finite count is included. This explains what a finite hull or a finite Burnside read loses, without claiming the Lean construction transfers to tournaments or that a finite tournament classifier refutes it.

## Exact replay

```js
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));}
const A=perm([0,1,2,3,4]).filter(p=>p.reduce((s,v,i)=>s+p.slice(i+1).filter(w=>w<v).length,0)%2===0);
const bit=(i,j)=>{let w=0;for(let a=0;a<i;a++)w+=4-a;return w+j-i-1;};
const act=(t,p)=>{let out=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let a=p[i],b=p[j];if(((t>>bit(Math.min(a,b),Math.max(a,b)))&1)===(a<b?1:0))out|=1<<bit(i,j);}return out;};
const seen=new Set,orb={},self={};
for(let t=0;t<1024;t++)if(!seen.has(t)){
 const S=new Set(A.map(p=>act(t,p)));for(const z of S)seen.add(z);
 const k=60/S.size;orb[k]=(orb[k]??0)+1;if(S.has(t^1023))self[k]=(self[k]??0)+1;
}
const id=a=>{let mx=Math.min(...a.map(p=>p[0])),my=Math.min(...a.map(p=>p[1]));return a.map(([x,y])=>[x-mx,y-my]).sort((u,v)=>u[0]-v[0]||u[1]-v[1]).map(p=>p.join(",")).join(";");};
const orbit=A=>Array.from({length:8},(_,i)=>id(A.map(([x,y])=>{if(i&4)x=-x;for(let j=0;j<(i&3);j++)[x,y]=[-y,x];return [x,y];})));
let P=new Map([["0,0",[[0,0]]]]);
for(let n=2;n<=5;n++){let Q=new Map;for(const a of P.values())for(const [x,y] of a)for(const [h,k] of [[1,0],[-1,0],[0,1],[0,-1]]){
const z=[x+h,y+k];if(a.some(p=>p[0]===z[0]&&p[1]===z[1]))continue;const b=[...a,z],s=orbit(b).sort()[0];Q.set(s,s.split(";").map(v=>v.split(",").map(Number)));}P=Q;}
function hull(a){const C=a.flatMap(([x,y])=>[[x,y],[x+1,y],[x,y+1],[x+1,y+1]]),U=[...new Map(C.map(p=>[p.join(","),p])).values()].sort((u,v)=>u[0]-v[0]||u[1]-v[1]);
const cross=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
const half=X=>{let H=[];for(const v of X){while(H.length>=2&&cross(H.at(-2),H.at(-1),v)<=0)H.pop();H.push(v);}return H.slice(0,-1);};return [...half(U),...half([...U].reverse())];}
let geo={};for(const a of P.values()){const h=hull(a),area2=h.reduce((s,[x,y],i)=>{const [u,v]=h[(i+1)%h.length];return s+x*v-u*y;},0);
const O=orbit(a),ch=O.slice(0,4).every(x=>!O.slice(4).includes(x));
(geo[area2]??=[]).push({shape:id(a),ch});}
console.log({orb,self,geo});
const facts=n=>n<2?1:n*facts(n-1);
const types=n=>n===5?[[2,2,1]]:[[2,2,2,1],[6,1]];
function S(n){let count=0;for(const parts of types(n)){
 const p=[];let q=0;for(const k of parts){for(let i=0;i<k;i++)p[q+i]=q+(i+1)%k;q+=k;}
 const seen=new Set;let f=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!seen.has(i*n+j)){
  let a=i,b=j;do{seen.add(Math.min(a,b)*n+Math.max(a,b));[a,b]=[p[a],p[b]];}while((a!==i||b!==j)&&(a!==j||b!==i));f++;
 }
 const aut=parts.reduce((a,t)=>a*t,1)*[...new Set(parts)].reduce((a,t)=>a*facts(parts.filter(x=>x===t).length),1);
 count+=2**f/aut;}return count;}
console.log({self5:S(5),self7:S(7)});

```
