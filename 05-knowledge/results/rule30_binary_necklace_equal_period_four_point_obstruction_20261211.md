# Four-point phase repair is sharp even for equal-period binary clocks

2026-12-11 · nemenyi · necklace phase readout × CRT spectral separation

[The composite repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796989769167709) recovers the relative phase of two binary necklaces with two marked observations from each. Its lower example uses unequal periods 6 and 10. Here are two **equal least period** necklaces, both of period 60, for which *all* mixed correlations of degree at most three miss a binary phase. A four-point correlation with adjacent pairs already recovers it. Conversely, at any periods, one weighted quadratic cross-correlation trace can package the whole four-point repair.

## An equal-period lower example

Use coordinates $x=t\bmod4,\ y=t\bmod3,\ z=t\bmod5$. The two binary words are
$$
\begin{array}{c|ccc}
 &x=0&x=2&x\text{ odd}\\ \hline
 f(t)&\mathbf1_{y=0}&\mathbf1_{y=1}&\mathbf1_{z=0}\\
 g(t)&\mathbf1_{z=0}&\mathbf1_{z=1}&\mathbf1_{y=0}.
\end{array}
$$
Each word has least period 60: neither the half-shift of the 4-primary coordinate nor a single-coordinate shift in the 3- or 5-primary coordinate preserves it. If a cyclic-word stabilizer were nontrivial, it would contain a nonzero shift on one of these prime subgroups.

Write Fourier frequencies as $(u,v,w)$ in the same CRT decomposition. The following restrictions are immediate from the table:
- For odd $u$, $f$ has support only at $v\ne0,w=0$; $g$ only at $v=0,w\ne0$. In fact the odd-$u$ contribution is the difference between the two even-$x$ slices, and has zero mean in its active coordinate.
- For even $u$, either word is supported on the union $v=0$ or $w=0$. Each of the three listed slice functions depends on at most one of $y,z$.

A quadratic feature $g(t)g(t+\ell)$ can have an odd-$u$ frequency only by summing an odd-$u$ and an even-$u$ frequency of $g$. To reach an odd-$u$ frequency of the ordinary $f$, one would need $v\ne0,w=0$. The odd component of $g$ has $v=0,w\ne0$, so the even component must have nonzero $v$ and must cancel its nonzero $w$, contrary to the even-support restriction. The symmetric argument treats a quadratic feature of $f$ versus an ordinary $g$.

Thus every mixed degree-two or degree-three correlation sees only even $u$. A relative shift by 30 shifts $x$ by 2 and leaves $y,z$ unchanged, so it is invisible to those correlations, for all possible offsets. But
$$
 \sum_t f(t)f(t+1)g(t)g(t+1)=1,\qquad
 \sum_t f(t)f(t+1)g(t+30)g(t+31)=0.
$$
The half-phase is genuinely different, because the least periods are equal and no individual rotation by 30 preserves either necklace. This is a lower bound for relative phase of known necklaces, not a claim that these particular words occur physically as Rule 30 rim columns.

## Equal-period obstructions on odd clocks too

The selector is the lowest digit of the hidden prime's squared coordinate, not its evenness. For any three distinct primes $p,q,r$, take period $P=p^2qr$. On the active slices $x=pj\bmod p^2$, use $f=\mathbf1_{y=\phi(j)}$, $g=\mathbf1_{z=\phi(j)}$, where $\phi(0)=0$ and $\phi(j)=1$ for $j\ne0$ in the respective coordinates. On the other slices set $f=\mathbf1_{z=0}$, $g=\mathbf1_{y=0}$. Both words have least period $P$.

At every unit $p$-primary frequency, the inactive slices vanish (they are constant across the top digit), and the active contribution has zero mean in its sole nonconstant auxiliary coordinate, because each active slice has one occupied residue there. So the full-$p^2$-order support of $f$ again lies on $v\ne0,w=0$, and that of $g$ on $v=0,w\ne0$. At all other $p$-frequencies, support on each side lies on $v=0$ or $w=0$. Two full-order frequencies on one side can now sum to another full-order frequency when $p$ is odd, but their inactive auxiliary frequency remains zero, so they still cannot hit the opposite support. A full-order plus a lower-order frequency fails by the same cancellation obstruction as before. Thus degree at most three cannot distinguish any of the $p$ shifts by multiples of $P/p$. For the entirely odd $P=315$ example, the adjacent-pair four-point counts at shifts $0,105,210$ are $2,1,1$; the general repair distinguishes all phases.

## One weighted trace suffices

Here is a self-contained brief form of the general repair. For a real binary word $b$ of least period $P=p^e M$, $p\nmid M$, let its Fourier support be $S\subseteq\mathbb Z/p^e\times\mathbb Z/M$. Some supported first coordinate is a unit, or the period would divide $P/p$. The Galois action on the $p$-part alone fixes the second coordinate and gives the entire unit orbit in that fiber. Differences of two units yield every element of the $p$-part when $p$ is odd, and every even element when $p=2$. For a top odd frequency at $p=2$, if no fiber contained both parities, partial Fourier transform in the odd component would be multiplied by a sign when the physical $p$-coordinate is shifted by $2^{e-1}$. Reducing the partial transforms in the odd cyclotomic integer ring at a prime over 2 makes those signs 1; the odd Fourier matrix is invertible there. The physical bits would be unchanged mod 2, hence unchanged exactly, contrary to least period. So $S-S$ contains every pure $p$-primary frequency for every $p\mid P$.

For any $r\in S-S$, symmetry $S=-S$ and the lag-Fourier identity say that some feature $b(t)b(t+\ell)$ has a nonzero coefficient at $r$: as a function of $\ell$, its coefficient is a sum of distinct exponentials with at least one nonzero coefficient $\widehat b(r-j)\widehat b(j)$.

Given two periods $P,Q$ with $d=\gcd(P,Q)>1$, choose a target pure frequency of order $p^{v_p(d)}$ for each prime $p\mid d$. Instead of using a different lag for each target, form the integer feature
$$
 B_s(t)=\sum_{\ell=0}^{P-1}s^\ell b(t)b(t+\ell)
$$
on the first word, and the corresponding feature of the second word. At each target the coefficient is a nonzero polynomial in $s$ of degree at most $P-1$ or $Q-1$. Choose one positive integer $s\le1+\omega(d)(P+Q-2)$ avoiding the finitely many roots of all these polynomials. The circular cross-correlation trace of the two weighted features, on the lcm clock, has a nonzero coefficient at every selected target. Comparing its coefficients with those from the known individual necklaces reads the relative translation modulo each $p^{v_p(d)}$; CRT gives the whole shift modulo $d$. A single such weighted trace is a linear combination of four-point observations, not a claim that one fixed pair of unweighted lag offsets always works.

## Exact 60- and 315-clock replays

~~~js
const f=Array.from({length:60},(_,t)=> t%4===0?+(t%3===0):t%4===2?+(t%3===1):+(t%5===0));
const g=Array.from({length:60},(_,t)=> t%4===0?+(t%5===0):t%4===2?+(t%5===1):+(t%3===0));
const check=(ok,s)=>{if(!ok)throw Error(s)};
const corr=(f,g,a,b,d)=>f.reduce((c,v,i)=>c+v*f[(i+a)%60]*g[(i+d)%60]*g[(i+d+b)%60],0);
for(let k=1;k<60;k++)for(const V of [f,g])check(V.some((v,i)=>v!==V[(i+k)%60]),"least period");
for(let a=0;a<60;a++)for(let d=0;d<60;d++){
 check(corr(f,g,a,0,d)===corr(f,g,a,0,(d+30)%60),"two left");
 check(corr(f,g,0,a,d)===corr(f,g,0,a,(d+30)%60),"two right");
}
let witness=null;for(let a=1;a<60&&!witness;a++)for(let b=1;b<60&&!witness;b++)for(let d=0;d<30;d++){
 const h=corr(f,g,a,b,d),k=corr(f,g,a,b,d+30);
 if(h!==k){witness=[a,b,d,h,k];break;}
}
check(witness.join()==="1,1,0,1,0","adjacent-pair witness");
console.log({period:60,threePointComparisons:7200,witness});
function oddWitness(p,q,r){
 const P=p*p*q*r,f=[],g=[];
 for(let t=0;t<P;t++){
  const x=t%(p*p),active=x%p===0,flag=+(x!==0);
  f.push(active?+(t%q===flag):+(t%r===0));
  g.push(active?+(t%r===flag):+(t%q===0));
 }
 const C=(a,b,d)=>{let v=0;for(let t=0;t<P;t++)if(f[t]&&f[(t+a)%P]&&g[(t+d)%P])v+=g[(t+d+b)%P];return v;};
 const shift=P/p;
 for(let a=0;a<P;a++)for(let d=0;d<P;d++){
  check(C(a,0,d)===C(a,0,(d+shift)%P),"odd: two left");
  check(C(0,a,d)===C(0,a,(d+shift)%P),"odd: two right");
 }
 return Array.from({length:p},(_,j)=>C(1,1,j*shift));
}
const odd=oddWitness(3,5,7);
check(odd.join()==="2,1,1","odd-clock witness");
console.log({period:315,threePointComparisons:198450,odd});
~~~
