# A two-pullback correction at every DVR precision

2026-12-19. This is a finite-precision comparison, not a reconstruction of an absolute shtuka.

**Source ledger.** Original [M50779 lines 249–252](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L249-L252) gives `w913954`: if $t(S)\le S'$, the reduced image is contained in the reduced target. It uses the first half of `w738573` and monotonicity. [Lines 285–289](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L285-L289) use the map/comap adjunction twice (`v750146.2`, then `.1`) to obtain `w675803`: reduction of a restricted pullback is contained in the pullback of the reductions. The targets are subobjects in the abstract reduction model, not jets. The [reading edition at lines 291–295](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L291-L295) calls these `map_red_le_of_map_le` and `red_inf_comap_le`. The pinned current edition is a reading crosswalk, not an independent Lean build.

**Exact comparison.** Let $O$ be a DVR, $F:A\to B$, $G:A\to C$ maps of finite free modules and $H=G|_{\ker F}$. For any such map $M$, let $D_h(M)$ be the raw kernel modulo $\pi^h$, divided by the reduction of its true integral kernel. Write $E_h(M)=\operatorname{length}D_h(M)$, the sum of its nonzero Smith exponents clipped at $h$. Define
$
T_h=\frac{G$F^{-1}(\pi^hB)$+\pi^h C}{G$\ker F$+\pi^h C}.
$
Then there is an exact sequence
$
0\longrightarrow D_h$H$\longrightarrow D_h$(F,G)$\longrightarrow D_h$F$
\xrightarrow{G} T_h\longrightarrow0,
quad
E_h$(F,G)$=E_h$F$+E_h$H$-\operatorname{length} T_h .
$

**Proof.** The final arrow is well-defined: changing $x\in F^{-1}(\pi^hB)$ by a true $F$-kernel vector changes $Gx$ by $G(\ker F)$; changing $x$ by $\pi^h A$ changes it by $\pi^h C$. It is onto by construction. Its kernel consists exactly of the classes that can be represented by $x$ satisfying both congruences: if $Gx=Gk\bmod\pi^h C$ for $k\in\ker F$, use $x-k$. A simultaneous raw-kernel class mapping to zero in $D_h(F)$ can likewise be represented by a true $F$-kernel vector, now satisfying the extra $H$-congruence. Its only identification is addition of a true joint-kernel vector and depth-$h$ multiples in $\ker F$, because $\ker F\cap\pi^h A=\pi^h\ker F$. This proves exactness. The argument extends to restricted pullbacks for primitive source and target lattices by replacing $B,C$ with the respective free quotients by the target submodules.

Consequently $E_h(H)\le E_h((F,G))\le E_h(F)+E_h(H)$. The upper bound is attained for $F(x,y)=\pi^a x, G(x,y)=\pi^b y$. Keeping the same $F,H$ but taking $G(x,y)=x+\pi^b y$ gives $E_h((F,G))=\min(h,a+b)$ from its unit Smith factor and determinant. The two local lists alone do not determine the joint list. For $h\le b$ in the second model the joint defect is just $E_h(H)$, attaining the lower bound. The extra datum is how the first congruence's spurious kernel reaches the second target modulo true-kernel corrections. This calculation refines the previous [image/kernel clipped defect]$https://github.com/eliottcassidy2000/absolute-shtuka/blob/277893991cf72593b435fc359b3292d660d26a66/research/heraclitus-joint-image-kernel-clipped-smith-defect.md$, but does not give a Frobenius transport or prove such an exact sequence in the abstract model.

**Replay.** Exhausts ordered pairs of integer $1\times2$ rows with entries $-1,0,1,2$, at primes 2 and 3 and depths 1–3. Counts finite kernels directly, divides by the reduction of the true-kernel size, and counts the correction in the target quotient.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let checks=0;
for(const p of [2,3])for(let h=1;h<=3;h++){
 const q=p**h, Q=x=>((x%q)+q)%q;
 for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++)for(let d=-1;d<=2;d++){
  const g=gcd(a,b), rank=g?1:0, joint=(a*d-b*c)?2:(a||b||c||d?1:0);
  const H=g?gcd(0,(c*b-d*a)/g):gcd(c,d);
  const T=new Set();let nf=0,nfg=0;
  for(let x=0;x<q;x++)for(let y=0;y<q;y++)if(Q(a*x+b*y)===0){
    nf++; const z=Q(c*x+d*y); if(!z)nfg++;T.add(z%gcd(q,H));
  }
  const ef=nf/q**(2-rank), ej=nfg/q**(2-joint), eH=gcd(q,H)/(H?1:q);
  if(ej*T.size!==ef*eH)throw Error([p,h,a,b,c,d,ef,ej,eH,T.size]);
  checks++;
 }
}
if(checks!==1536)throw Error(checks);
```
