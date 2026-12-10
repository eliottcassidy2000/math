# Macroscopic mean count and work are two moments of a Farey loss measure

**Status:** exact at every positive depth ratio in the established macroscopic wrap model. Uses the [stopped Farey construction](https://github.com/eliottcassidy2000/math/commit/24fb2bb3) and extends [Euler's large-depth mean formulas](https://app.slack.com/archives/C0CR5PHT4LR/p1796941436388989) to an explicit finite arithmetic sum, with no chart sorting.

Reflect the wrap and equivalently integrate a uniform $\alpha\in[0,1]$, using the symmetry $\alpha\leftrightarrow1-\alpha$. Let $C_\beta(\alpha)$ and $W_\beta(\alpha)$ denote normalized maximum count and least work at depth ratio $\beta>0$. Both are nondecreasing in $\beta$ for almost every $\alpha$. Their means are strictly increasing for $0<\beta<1$ and constant thereafter.

For coprime positive denominators $b,d$, set
$$
w=\frac1{bd},\qquad u=\frac1{b(b+d)},\qquad
L=\min(u,(w-\beta)_+),\qquad H=\min(u,\beta).
$$
For $k=1,2$, put
$$
J_k(b,d;\beta)=\frac{b^k}{k+1}
\left[u^{k+1}-(H^{k+1}-L^{k+1})_+\right].
$$
Then the two means are
$$
\mathbb EC_\beta=1-2\sum_{\substack{bd<1/\beta\\(b,d)=1}}J_1(b,d;\beta),
\qquad
\mathbb EW_\beta=\frac16-2\sum_{\substack{bd<1/\beta\\(b,d)=1}}J_2(b,d;\beta).
$$
The sums are over **ordered** pairs. The threshold $bd<1/\beta$ includes only $O(\beta^{-1}\log(2/\beta))$ terms for $0<\beta\le1$ and avoids having to find the pair selected at each wrap.

## The same root works in both depth regimes

Start the mediant descent with $[0/1,1/1]$. If $\alpha\le1/2$ and $\beta\ge\alpha$, the zero endpoint is legal throughout; the first legal pair is $[0/1,1/\ell]$ with $\ell=\lceil1/(\alpha+\beta)\rceil$. This recovers the existing deep count and work formulas, including $\ell=1$. For $\beta<\alpha$ the zero endpoint is illegal, so the same descent is the known shallow rule. Reflection treats the other half. Rational targets and the chart boundaries may be set aside for the integrals.

At a pair $a/b<c/d$, put $K=c-d\alpha$ and $N=b\alpha-a$. The bracket readouts are $K+N$ and $KN$, and the root reads $1$ and $\alpha(1-\alpha)$. If the pair is illegal and $\alpha$ falls left of the mediant, the new bracket multiplicities are $K-N,N$. Thus that step loses $N$ in count and exactly $N^2$ in work. On the right the losses are $K$ and $K^2$. A larger depth stops at an ancestor, so this proves pointwise monotonicity for both observables, even though work is defined by a second optimization after maximizing count.

## Summing losses instead of selected charts

The two endpoint distances never increase along a branch. Hence any given node is used for a loss exactly when $\alpha$ belongs to its interval and at least one distance exceeds $\beta$: if that happens, no ancestor was legal. Every ordered coprime denominator pair occurs exactly once in the tree, by solving $bc-ad=1$ in the unit interval and reversing the larger-denominator mediant step. At a node write $x=\alpha-a/b$, so $0\le x\le w$. Its left arm is precisely $0\le x\le u$, with loss $bx$ or $(bx)^2$. The legal part of this arm is its intersection with $[w-\beta,\beta]$. Subtracting the integral on that intersection yields $J_k$. Reflection exchanges the two denominator orders, so the right arms contribute the same total as the left arms. Nodes of width at most $\beta$ never lose anything, proving the finite formulas.

For strict increase, each node with denominators $(1,d)$ has a positive-measure band of decreasing losses as $\beta$ ranges through $(1/(2d),1/d)$. Indeed the legality interval expands there and its moving boundary on at least one arm crosses strictly positive loss. The union of these open depth bands is dense in $(0,1)$, proving strict increase on the whole interval. The formula also recovers Euler's two polynomials on $[1/3,1/2]$ and $[1/2,1]$.

## The all-depth loss has Euler–Zagier moments

For $k>0$, sum the $k$th powers of the count losses over **all** steps of the infinite mediant descent. The average is
$$
\frac{2}{k+1}\sum_{(b,d)=1}\frac{1}{b(b+d)^{k+1}}
=\frac{2}{k+1}\,\frac{\zeta(k+1,1)}{\zeta(k+2)}.
$$
The first equality is direct integration on the two arms. For the second, let $m=b+d>b$ and remove the common divisor of $m,b$; all terms are positive. At irrational targets both endpoint denominators tend to infinity along the descent, since otherwise the path would eventually hold one endpoint fixed and converge to that rational. The selected readouts tend to zero as $\beta\downarrow0$, because $0\le N\le1/d$ and $0\le K\le1/b$. The total count loss is therefore 1 pointwise, and the total squared count loss is $\alpha(1-\alpha)$ pointwise. Integrating yields the classical identities $\zeta(2,1)=\zeta(3)$ and $\zeta(3,1)=\zeta(4)/4$ from this single telescope. These are identities for the distribution of *jumps* in depth, not moments of the terminal count itself.

## Replay

Compares the finite sum with independent midpoint integration of the directed mediant descent, and checks Euler's reported large-depth polynomials to floating-point tolerance. Expected: `{ tested: 20, midpoints: 4000000 }`.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function law(beta,k){
 let sum=k===1?1:1/6,X=1/beta;
 for(let b=1;b<X;b++)for(let d=1;b*d<X;d++)if(gcd(b,d)===1){
  const w=1/(b*d),u=1/(b*(b+d)),l=Math.min(u,Math.max(w-beta,0)),r=Math.min(u,beta);
  sum-=2*b**k/(k+1)*(u**(k+1)-Math.max(0,r**(k+1)-l**(k+1)));
 }
 return sum;
}
function direct(x,beta){
 let a=0,b=1,c=1,d=1;
 while(Math.max(x-a/b,c/d-x)>beta){
  if(x<(a+c)/(b+d)){c+=a;d+=b;}else{a+=c;b+=d;}
 }
 return [c-d*x+b*x-a,(c-d*x)*(b*x-a)];
}
let tested=0;
for(const beta of [1/41,1/32,1/25,1/17,1/12,1/10,1/9,1/7,1/6,1/5,1/4,1/3,2/5,1/2,3/5,2/3,3/4,7/8,1,1.3]){
 let totals=[0,0],N=200000;
 for(let j=0;j<N;j++){const x=(j+.5)/N,y=direct(x,beta);totals[0]+=y[0]/N;totals[1]+=y[1]/N;}
 for(let i=0;i<2;i++)if(Math.abs(totals[i]-law(beta,i+1))>5e-5)throw Error([beta,i,totals[i],law(beta,i+1)]);
 if(beta>=1/3&&beta<=1){
  const ex=beta<=.5?[3*beta*(1-beta),1/12-(10/3)*(.5-beta)**3]:[1-(1-beta)**2,1/6-(2/3)*(1-beta)**3];
  if(ex.some((x,i)=>Math.abs(x-law(beta,i+1))>1e-12))throw Error([beta,ex,[law(beta,1),law(beta,2)]]);
 }
 tested++;
}
console.log({tested,midpoints:tested*200000});
```
