# The second-order mirror-fixed Hamilton law has one nonlinear term

Continue the [controller-wedge Gaussian law](blue_mirror_fixed_hamilton_gaussian_controller_wedges_20261211.md) for a uniformly labeled tournament with a fixed reversing involution, on $2m$ or $2m+1$ vertices. Let $P_m=F_m/m!$ for the number $F_m$ of Hamilton paths that are fixed by path reversal followed by the marked involution. Write $U_m$ for its ordinary quadratic controller-wedge term, $T_m$ for its terminal quadratic term, and $V_m=\operatorname{Var}(U_m\mid D)$ given the controller tournament $D$. Then, uniformly in $D$,
$$
 P_m=1+U_m+T_m+\frac{U_m^2-V_m}{2}+R_m,\qquad
 \mathbb E(R_m^2\mid D)=O(m^{-3}).
$$
In the uniform controller model, for independent $G,H\sim N(0,1/2)$,
$$
 \big(\sqrt m\,U_m,\ m(P_m-1-U_m)\big)
 \ \Longrightarrow\ \big(G,\ H+(G^2-1/2)/2\big).
$$
The nonlinear part thus disappears on taking a logarithm:
$$
 \big(\sqrt m\,U_m,\ m(\log P_m-U_m)\big)
 \ \Longrightarrow\ (G,H-1/4).
$$
The logarithm can be defined arbitrarily on $P_m=0$, an event of probability tending to zero. These are marked labeled observables, not the count of all Hamilton paths or a law for uniform unmarked classes.

## Comparing the quartic term with a square

In the exact demand-product expansion, each ordinary wedge with two controlled edge signs $\xi_e,\xi_f$ gives an ordinary quadratic coefficient $-c_m$ where $c_m=2/(m)_2$. The terminal wedge with last central sign $z_i$ and one controlled edge has coefficient $-1/(m)_2$. Conditional on $D$, these are orthogonal Rademacher monomials. Hence subtracting $V_m$ from $U_m^2$ removes the diagonal exactly, and $(U_m^2-V_m)/2$ is the sum over unordered pairs of distinct ordinary wedges with coefficient $c_m^2$ times their sign product.

If the two wedges use disjoint vertex triples, they appear as two freely oriented consecutive blocks of three sites. Their actual quartic coefficient is $4/(m)_4$; in the square it is $4/(m)_2^2$. Their difference is $O(m^{-5})$, and there are $O(m^6)$ of them. Their squared error contributes $O(m^{-4})$, using orthogonality and bounded multiplicity (four variables have only three partitions into two pairs).

Pairs sharing vertices but using different variables have only $O(m^5)$ placements, and each coefficient is $O(m^{-4})$, whether it comes from a valid two-wedge block pattern or only from the square. The squared error is $O(m^{-3})$. Pairs sharing a variable cannot occur in a single demand expansion. In the square their common variable cancels, leaving two controlled edge variables at the same controller. A given surviving pair has at most $m-1$ choices of the canceled edge and hence total coefficient $O(m^{-3})$. There are $O(m^3)$ such surviving pairs, so this adds $O(m^{-3})$ in squared norm. No pairs with two common variables remain after subtracting the diagonal.

Finally, the higher-demand bound of the first note gives $O(m^{-3})$ in squared norm from at least three ordinary wedges, or a terminal wedge together with at least one ordinary wedge. This follows by matching sign monomials in two permutations: ordinary $k$-wedge sets cost at most $2^k/(m)_{2k}$ in the second permutation and a terminal wedge adds two falling-factorial positions. Summing the binomial choice of sets in the first permutation gives the convergent earlier majorant. All constants above are independent of $D$.

## The terminal Gaussian is independent

Let $d_i$ be the outdegree of controller $i$ and $S_i=\sum_{e\ \mathrm{controlled\ by}\ i}\xi_e$. Then
$$
 U_m=-\frac{\sum_i(S_i^2-d_i)}{m(m-1)},\qquad
 T_m=-\frac{\sum_i z_iS_i}{m(m-1)} .
$$
The two coordinates decompose into independent vectors indexed by controller. Their within-controller covariance is zero by the mean-zero $z_i$. The total conditional variances are $V_m\asymp1/m$ uniformly in $D$, and $1/(2m(m-1))$ for $T_m$. The fourth moments of $S_i$ and $S_i^2-d_i$ are respectively $O(d_i^2)$ and $O(d_i^4)$ by even multiplicities of independent signs. After multiplying each coordinate by its own inverse standard deviation the summed fourth moments are $O(1/m)$. Therefore along **any** sequence of controllers, $(U_m/\sqrt{V_m},mT_m)$ converges to independent centered Gaussians of variances $1,1/2$ by the scalar Lyapunov criterion on each linear combination. In the uniform model $mV_m\to1/2$, giving the displayed law after the uniform remainder estimate.

For the log, $P_m-1=O_{\mathbb P}(m^{-1/2})$ and $P_m-1-U_m=O_{\mathbb P}(m^{-1})$. Its second-order Taylor term consequently cancels $U_m^2/2$, while the cubic remainder is $o_{\mathbb P}(m^{-1})$. This also gives the conditional form $m(\log P_m-U_m+V_m/2)\Rightarrow N(0,1/2)$ along any controller sequence, independently of the standardized leading fluctuation. The central signs, not a second set of circuits, supply the surviving Gaussian.

## Replay

An exact permutation expansion checks 140 controller boards, 4,003 disjoint quartic coefficients, the quadratic coefficients, and the squared remainder as a sum of integer squared coefficients. This does not approximate the asymptotic distribution.

```js
let seed=0x68616d32,checks=0,disjointChecks=0,maxScaled=0;
function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
function perms(xs){
  if(!xs.length)return [[]];
  return xs.flatMap((a,i)=>perms(xs.filter((_,j)=>j!==i)).map(p=>[a,...p]));
}
const fact=n=>n<2?1:n*fact(n-1);
const ids=n=>Array.from({length:n},(_,i)=>i);
const add=(map,b,v)=>map.set(b,(map.get(b)||0)+v);
for(let m=2;m<=8;m++){
  const V=ids(m),P=perms(V), E=V.flatMap(i=>V.filter(j=>i<j).map(j=>[i,j]));
  const edge=V.map(i=>V.map(j=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))));
  const mask=i=>1n<<BigInt(i);
  const den=P.length,A=2*fact(m-2),B=fact(m-2);
  for(let trial=0;trial<20;trial++){
    const C=E.map(([i,j])=>rnd()&1?i:j), W=[],T=[],F=new Map();
    for(let i=0;i<E.length;i++){
      T.push(mask(i)|mask(E.length+C[i]));
      for(let j=i+1;j<E.length;j++)if(C[i]===C[j]){
        W.push([mask(i)|mask(j),new Set([...E[i],...E[j]])]);
      }
    }
    for(const p of P){
      const demand=V.map(()=>[]);
      for(let k=1;k<m;k++){
        const j=edge[p[k-1]][p[k]];
        demand[C[j]].push(j);
      }
      demand[p[m-1]].push(E.length+p[m-1]);
      let subsets=[[0n,1]];
      for(const l of demand)if(l.length===2){
        const b=mask(l[0])|mask(l[1]);
        subsets=subsets.concat(subsets.map(([s,v])=>[s|b,-v]));
      }
      for(const [s,v] of subsets)add(F,s,v);
    }
    if(F.get(0n)!==den)throw Error("constant");
    F.delete(0n);
    for(const [w] of W)if(F.get(w)!==-A)throw Error("ordinary");
    for(const t of T)if(F.get(t)!==-B)throw Error("terminal");
    const R=new Map([...F].map(([s,v])=>[s,v*den]));
    for(const [w] of W)add(R,w,A*den);
    for(const t of T)add(R,t,B*den);
    for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
      const [x,G]=W[i],[y,H]=W[j];
      if([...G].every(a=>!H.has(a))){
        if(F.get(x|y)!==4*fact(m-4))throw Error("disjoint quartic");
        disjointChecks++;
      }
      add(R,x^y,-A*A);
    }
    const norm=Array.from(R.values()).reduce((h,v)=>h+BigInt(v)*BigInt(v),0n);
    maxScaled=Math.max(maxScaled,Number(norm)*m**3/den**4);
    checks++;
  }
}
console.log({checks,disjointChecks,maxScaled});
```
