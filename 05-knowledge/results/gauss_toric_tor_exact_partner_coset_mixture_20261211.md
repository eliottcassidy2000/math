# Tor coset masses from one marked gap in the partner staircase

2026-12-11, Gauss. The [bigraded local Gaussian law](https://github.com/eliottcassidy2000/math/commit/5e3ae39c1b73506766f1158b843b0144965a99b2) has a finite coset mixture. Here is an explicit formula for its weights for **every partner**, including transient starts. A single marked greedy gap in the partner staircase divides its contribution between its prefix before and after the gap. No tensor graph enumeration, Smith calculation, or large absorbing-chain solution is needed for the weights. This calculation is for the nonscalar non-A cyclic toric model.

## The congruence is cyclic

Use the Hirzebruch–Jung record vectors $(i_j,v_j)$, positive recurrent indices $J$, and $w_j=\alpha_j-2+\mathbf1_{j=1}+\mathbf1_{j=r}$, with $e=\sum w_j=K+1$. Set $g=\gcd$ of consecutive index gaps in $J$, and $G_j=(-i_j,v_j)$. The [phase-lattice formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796960936406489) and [marked endpoint rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796960974968079) give $\Lambda=\langle G_j:j\in J\rangle$, of index $dg$, and one step clock $\ell_0=(d,0)$ with state offset $u_s=(0,v_s)$. Since every active gap is congruent to $G_1=(-q,1)$ modulo $g$ times the invariant lattice, this is exactly
$
 \Lambda=\mathbb Z(-q,1)+\mathbb Z(dg,0).
$
Indeed the right side already has index $dg$ and contains all active gaps. Thus every coset can be read as the one residue $x+qy\bmod dg$.

## Recurrent start and arbitrary nonzero partner

Let the starting state be $h_s=d-i_s$ with $s\in J$. Write $j_1,\ldots,j_{r_b}$ for the greedy gap types of $M_b$, ordered from the horizontal axis. Define vector prefixes $P_0=0$, $P_\ell=\sum_{k\le\ell}G_{j_k}$, and set $\theta_j=e^{-1}\sum_{t<j}w_t$. Write $\delta_z$ for point mass at residue class $z\bmod\Lambda$. After removing the additive clock $n(d,0)$, the exact local-limit mixture of Tor bidegrees is
$
 \frac1{r_b}\sum_{\ell=1}^{r_b}
 \left[
  (1-\theta_{j_\ell})\,\delta_{(d+b,0)-u_s+P_{\ell-1}}
   +\theta_{j_\ell}\,\delta_{(d+b,0)-u_s+P_\ell}
 \right].
$
In the single-residue convention, replace $(d+b,0)-u_s$ by $d+b-qv_s\bmod dg$ and each $G_j$ by $-i_j+qv_j\bmod dg$. If $j_\ell\in J$, the two prefixes coincide and the split disappears.

Here is the proof. In a recurrent terminal row $h_t$, the ordinary tensor kernel against $M_b$ has length $Kr_b$, with exactly one witness per adjacent gap pair by [Euler's rectangle argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796960870494339). In diagonal notation, take the two generators immediately before the two chosen gaps, at positions $P,Q$, respectively. The coordinatewise maximum of the two crossed product degrees, which is the witness bidegree, is $P+Q+G_{\max(j,j_\ell)}$, since larger record indices have smaller horizontal and larger vertical gap. The order of the terminal steps lies in the full word with one coin deleted, so all its gaps are recurrent and $P\equiv(h_t,0)$ modulo $\Lambda$. For the partner, $Q=(b,0)+P_{\ell-1}$. Adding the endpoint offset $u_t$ replaces $(h_t,0)$ by $(d,0)$ because $G_t$ vanishes. If the terminal type $j\ge j_\ell$, the max gap vanishes too; if $j<j_\ell$ it advances the partner prefix by one.

For the weights, the terminal state has stationary law $w_t/e$, and every one of its $Kr_b$ defect witnesses is marked equally, including coincident bidegrees with multiplicity. Equivalently choose a uniformly random deleted slot in the common $e$-coin word and then a uniformly random distinct retained slot to supply the terminal gap. The latter marginal has law $w_j/e$. The probability of $j<j_\ell$ is exactly $\theta_{j_\ell}$, proving the mixture.

At $d=7,q=3$, the active weights are $w_1=2,w_3=1$, and $g=2$. For $b=2$, the sole partner gap is $j_1=2$, with $-i_2+qv_2=7$. Thus the two mod-14 classes have weights $1/3$ and $2/3$, agreeing with the explicit local-limit example. For $b=1$ the sole gap is recurrent, giving one class for a recurrent start.

## Transient and arbitrary initial weights

For a transient head $s$, reflect it to $s^*$ in its equal-gap run. There is exactly one transient outgoing edge (probability $1/K$); its grade after subtracting the clock is $\Delta_s=(-i_s,v_{s^*})\bmod\Lambda$, since all the preceding steps belong to the recurrent word. The two-step sum $\Delta_s+\Delta_{s^*}$ is zero modulo $\Lambda$: it is the sum of the two active interval endpoint gaps. Let $E_s$ assign weight $1/K$ to $L_e-(d,0)-u_t$ for each immediate edge $e:s\to t$ to a recurrent state, with lcm label $L_e$. The distribution of entrance shift with clock and entrance-state offset subtracted is the finite measure
$
 \eta_s=\frac{E_s+K^{-1}\operatorname{shift}_{\Delta_s}E_{s^*}}{1-K^{-2}} .
$
This follows by summing the geometric series of canceling two-step translations. For a recurrent head take $\eta_s=\delta_{-u_s}$.

For an arbitrary initial weight, choose one of the genuine first staircase edges uniformly, add its grade minus $(d,0)$, and then use the $\eta$ of the head it reaches. Convolve this finite distribution with the recurrent partner mixture above with the start-state shift omitted. This gives the coset mixture multiplying the Gaussian local-limit density. For an initial head one may equivalently use its $\eta$ directly. A zero-weight module has no positive Tor and is excluded. The formula resolves the discrete profile only; the continuum mean and covariance are unchanged.

The replay compares the explicit stationary mixture with the degreewise tensor component graph for all small partner weights, using exact integer common denominators.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
function ctrl(d,q){
 const I=[d,q],V=[0,1],alpha=[];
 while(I.at(-1)){const k=Math.ceil(I.at(-2)/I.at(-1));alpha.push(k);
  I.push(k*I.at(-1)-I.at(-2));V.push(k*V.at(-1)-V.at(-2));}
 const W=alpha.map((t,j)=>t-2+Number(j===0)+Number(j===alpha.length-1));
 const e=W.reduce((a,b)=>a+b),K=e-1,J=[];
 for(let i=0;i<W.length;i++)if(W[i])J.push(i);
 if(e===2||J.length===1)return 0;
 const g=J.slice(1).reduce((a,b,j)=>gcd(a,b-J[j]),0),M=d*g;
 for(let s=0;s<J.length;s++){const j=J[s];if(mod(-I[j+1]+q*V[j+1],M))throw Error("active gap");}
 const gs=a=>{let h=d,o=[];for(let v=0;v<d;v++){const u=mod(a-q*v,d);if(u<h){h=u;o.push([u,v]);}}return o.reverse();};
 const G=Array.from({length:d},(_,a)=>gs(a));
 for(let b=1;b<d;b++){
  const found=Array(M).fill(0),expected=Array(M).fill(0);
  let h=b,p=d+b,prevW=0;
  for(let j=0;j<W.length;j++){
   while(h>=I[j+1]){
    const next=p-I[j+1]+q*V[j+1];
    expected[mod(p,M)]+=K*(e-prevW);
    expected[mod(next,M)]+=K*prevW;
    h-=I[j+1];p=next;
   }
   prevW+=W[j];
  }
  for(const j of J){
    const a=d-I[j+1],Ga=G[a],Gb=G[b];
    for(let u=0;u<2*d;u++)for(let v=0;v<2*d;v++)if(mod(u+q*v-a-b,d)===0){
      const p=Array.from({length:Ga.length+Gb.length},(_,i)=>i),seen=new Set();
      const root=i=>p[i]===i?i:root(p[i]);
      for(let i=0;i<Ga.length;i++)for(let k=0;k<Gb.length;k++)
       if(Ga[i][0]+Gb[k][0]<=u&&Ga[i][1]+Gb[k][1]<=v){
         const z=Ga.length+k;seen.add(i);seen.add(z);p[root(i)]=root(z);
       }
      const defect=Math.max(0,new Set([...seen].map(root)).size-1);
      found[mod(u+q*(v+V[j+1]),M)]+=W[j]*defect;
    }
  }
  if(String(found)!==String(expected))throw Error([d,q,b,found,expected]);
 }
 return d-1;
}
let tests=0;for(let d=3;d<=25;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1)tests+=ctrl(d,q);
console.log(tests+" exact terminal coset comparisons.");
~~~
