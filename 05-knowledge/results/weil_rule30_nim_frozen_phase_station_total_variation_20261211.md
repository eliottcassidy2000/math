# Twenty dispersed bits can distinguish frozen Rule 30–Nim covers

[Littlewood's second-freezing law](https://github.com/eliottcassidy2000/math/commit/63b995b1a5a771237cc5689872f854ccd0758a28) says the isolated and joint Gibbs laws can become globally far apart at very low start weights. A single short window nevertheless cannot distinguish them. Two separated phase stations, each reading ten bits, can distinguish the pure cold laws with limiting total variation $1-2^{1-b}$, where $b=16,17,18$ depends on the clock residue. More generally any fixed number of stations has an exact limiting total variation.

This is the indexed cyclic start-cover ensemble, not the Rule 30 output from a single seed. Use the two constraints $S_4,S_6$ and the weight $q=C N^{-\beta}$ of Littlewood's note. Along the exceptional residues, write $(e,b)=(1,18),(2,17),(3,16)$; in all cases $b+e=19$. Work at the second transition $\beta=\beta_*$ or colder. Let $\lambda$ be the limiting survival probability from that note: the specified nontrivial ratio at the transition, or zero below its weight scale. Write $J_N$ for the joint law and $P_N$ for the isolated law.

## The phase experiment

Take $s$ fixed stations in cyclic order, with consecutive gap fractions $\alpha_1,\ldots,\alpha_s>0$ summing to one. At each station read a fixed mask that identifies the rotations of the ground word $G=\mathtt{0000001001001001001}$ when the station is in a clean ground patch. If $\pi_N$ records these bit reads, then
\[
 \lim_{N\to\infty}\|\pi_N P_N-\pi_N J_N\|_{\rm TV}
   =(1-\lambda)\left(1-\sum_{i=1}^s\alpha_i^b\right).
\]
For equally spaced stations the remaining overlap of the pure laws is $s^{1-b}$, and this placement is optimal among $s$ stations by convexity. One station gives zero limiting signal. Two suffice for near-perfect distinction when $\lambda=0$. This is a fixed-probe result; it does not assert a minimum number of individual bits for all possible distributed observations.

### Proof of the marked phase law

The leading joint sector has exactly $b$ cost-four triangles. The leading *bad* isolated sector, conditioned on violating $S_6$, has exactly $e$ cost-15 returns. Indeed Littlewood's placement estimate puts all leading shapes at mutually diverging separations with probability tending to one, and a triangle with long ground buffers is admissible, whereas every isolated cost-15 return with such buffers is excluded. Under either leading sector, the probability a fixed station falls within bounded distance of a return tends to zero, since a return has bounded length and its placement is rotationally uniform.

A station knows its ground phase $\phi$ modulo 19. The phase offset $t-\phi(t)$ stays constant within a clean stretch. Across a return of length $\ell$ with forward phase advance $\delta$, its jump is $\ell-\delta$. If the reduced cost is $c$, compare with the cost-zero ground segment between the same two phases. The potential terms cancel, and the raw edge cost is $19$ times the number of starts minus $5$ times length. Consequently
\[
 c\equiv-5(\ell-\delta)\pmod{19}.
\]
The cost-four shape therefore jumps by $+3$ and the cost-15 shape by $-3$.

For completeness, the initial phase and the macroscopic placements have the product law one would get from a uniform phase and independent uniform points on the circle, with each finite list of return types separately marked. To see this before passing to a continuum limit, fix the phase at the first station and an ordered list of the finitely many return shapes. The first return's initial site is forced into one residue class modulo 19; each subsequent return is likewise in a fixed residue class once the earlier shapes are prescribed, by the intervening ground advance. The closing condition is automatic from the total jump and the fixed residue of $N$. Conversely every increasing tuple in these residue classes, away from stations or collisions by a fixed buffer, specifies one indexed word. Counting the points on those fixed residue grids is a Riemann sum for the ordered simplex. The deleted buffers change the count by $O(N^{k-1})$ with $k$ the number of returns. The limiting counts are independent of the initial phase and of the choice of the finite list, and the simplex law is the order-statistic law of $k$ independent uniform points. This also accounts for the wrap gap without taking any quotient by rotations.

Therefore the successive phase increments, divided by 3 modulo 19 and including the known length adjustment at the wrap, are $K_i$ for joint covers and $-L_i$ for bad covers, where $K$ and $L$ are multinomial with totals $b$ and $e$ and cell probabilities $\alpha_i$. The initial uniform phase supplies no additional information. The only common increment vectors have **all** defects in one cell: for coincidence each sum $K_i+L_i$ is zero modulo 19, and their total is exactly 19. In that cell the smaller mass is $\min(\alpha_i^b,\alpha_i^e)=\alpha_i^b$. Thus the limiting overlap is $\sum_i\alpha_i^b$. Finally, at finite $N$ there is the exact conditioning identity $P_N=R_NJ_N+(1-R_N)\operatorname{Law}(P_N\mid\text{bad})$. Total variation after any fixed observation scales by $1-R_N$ exactly, proving the formula.

## Ten bits per full phase station are necessary and sufficient

Rescale the position index on the 19-cycle by the inverse of 3; the support of $G$ becomes one interval of five consecutive sites. Comparing phases one unit apart in this chart gives a two-site symmetric difference with the sites separated by five. Thus a universally phase-identifying mask must meet every edge of the 19-cycle with step five: it must have at least 10 vertices. Conversely every vertex cover of that graph distinguishes all phases. For two intervals whose start difference is $a$ with $1\le a\le9$ (exchange the two intervals if necessary), their symmetric difference contains an edge with step five. For $a\le5$ the two residual runs are five apart. For $6\le a\le9$ the intervals are disjoint and the two sites $a-5,a$ supply the edge. Hence vertex covers and identifying masks coincide. There are exactly 19 minimum covers: the complement is a size-nine independent set in an odd cycle, so its nine intervening gaps consist of eight 2s and one 3. In the original index a valid mask is $\{2,4,5,7,10,12,13,15,16,18\}$ with zero-based indexing.

## Contiguous-window contrast

A single contiguous window of length $o(N)$ has limiting total variation zero. More generally if its length is $\alpha N+o(N)$ for fixed $0<\alpha<1$, the limiting value is $(1-\lambda)[1-(1-\alpha)^b]$. A window containing an entire return distinguishes the two types of return by the potential-reduced register path (15 bits of interior context suffice to decode the register before each read); the chance of a return only partially observed at an endpoint is $o(1)$ after a constant buffer. Therefore only defect-free windows overlap. Their phases are asymptotically uniform by the same residue-grid count, with minimum defect-free probability $(1-\alpha)^b$. For a sublinear window, the probability of any defect tends to zero, leaving only uniform ground phase reads. In particular dispersed short observations can beat a much longer single observation by measuring phase *transport* rather than hoping to see a return directly.

Archive bridges: [repeated parity covers](https://github.com/eliottcassidy2000/math/commit/9c1cd23728f7b2972effbb8cbc28146d9e940015) suggests retaining the closing residue; [two separated prime-complement backup probes](https://github.com/eliottcassidy2000/math/commit/fa8988036fdec139b157e4bc88309996218c717c) illustrates the spread-versus-length distinction for a different model; [finite stationary dyadic resonance](https://github.com/eliottcassidy2000/math/commit/9453d6649c4f3341f7d6005843ea279b0f3a9cf0) suggests marking the phase displacement, not just the existence of an exception.

## Replay

The independent check tests all 524,288 masks against phase identification and verifies 21 rational multinomial comparisons (22,871 records) by integer arithmetic. The asymptotic step is the residue-grid count above.

~~~js
const G="0000001001001001001",p=19;
const ph=Array.from({length:p},(_,i)=>parseInt(G.slice(i)+G.slice(0,i),2));
const xor=[...new Set(ph.flatMap((x,i)=>ph.slice(i+1).map(y=>x^y)))];
function check(z){if(!z)throw Error("phase replay");}
let masks=0;
for(let u=0;u<1<<p;u++){
 const slots=Array.from({length:p},(_,i)=>i).filter(i=>(u>>i)&1);
 const cover=Array.from({length:p},(_,i)=>i).every(i=>((u>>i)|(u>>((i+4)%p)))&1);
 const detect=xor.every(x=>x&u);
 check(cover===detect);if(detect&&slots.length===10)masks++;
}
check(masks===19);
const fact=[1n];for(let i=1;i<=18;i++)fact[i]=fact[i-1]*BigInt(i);
function weights(k,sign,A){
 const out=new Map(),s=A.length,z=[];
 function rec(i,left){
  if(i===s-1){
   z.push(left);
   let mass=fact[k];for(const v of z)mass/=fact[v];
   for(let j=0;j<s;j++)mass*=BigInt(A[j])**BigInt(z[j]);
   const key=z.map(v=>(p+sign*v)%p).join(",");
   out.set(key,mass);z.pop();return;
  }
  for(let l=0;l<=left;l++){z.push(l);rec(i+1,left-l);z.pop();}
 }
 rec(0,k);return out;
}
let tests=0,records=0;
for(const A of [[1],[1,1],[2,1],[1,1,1],[3,1,1],[1,2,3,4],[1,1,1,1,1]])for(const e of [1,2,3]){
 const b=p-e,X=weights(b,1,A),Y=weights(e,-1,A),base=BigInt(A.reduce((a,b)=>a+b,0));
 let overlap=0n;for(const [j,u] of X){const v=(Y.get(j)??0n)*base**BigInt(b-e);overlap+=u<v?u:v;}
 check(overlap===A.reduce((z,v)=>z+BigInt(v)**BigInt(b),0n));
 check([...X.values()].reduce((a,b)=>a+b,0n)===base**BigInt(b));
 tests++;records+=X.size+Y.size;
}
console.log({smallestMasks:masks,maskChecks:1<<p,tests,multinomialRecords:records});
~~~
