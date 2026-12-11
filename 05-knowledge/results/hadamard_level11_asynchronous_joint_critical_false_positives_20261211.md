# Unequal Tate lift depths restore a positive false-positive mass at the joint critical order

December 11, 2026. Work in the [level-11 marked-lattice divided quadratic](riemann_level11_joint_branch_lattice_square_law_20261211.md) and the [equal-depth joint moment](https://app.slack.com/archives/C0CR5PHT4LR/p1796956280294949). Let \(L_n,R_m\) be the two marked endpoint counts with \(1\le n\le m\), indexed beyond the marked 25-kernels. Under \(L_nR_m^2\)-weighting in the actual prime population, the finite-but-not-both-infinite fraction is **exactly**
\[
      \frac{m-n+(30/124)5^{-(m-n)}}{m+1}.
\]
Thus when \(m/n\to a>1\), the false-positive weight tends to \(1-1/a\), despite the joint total moment order being exactly three. For matched depths it tends to zero. These are prime averages at fixed depths before sending the depths to infinity; no Hodge-line interpretation is used.

## Haar unequal-depth formula over any odd residue prime \(p\)

For independent Haar \(b,e,c\in\mathbb Z_p\), put \(g(y)=by^2+ey-c\), and define the counts by \(g(pz)=0\bmod p^n\) and the reciprocal congruence modulo \(p^m\), with \(z\) ranging over \(p^n\) or \(p^m\) residues respectively. Write \(d=\min(v_p(b),v_p(e),v_p(c))\). For \(u,v>0,\ t=u+v\), the mixed moment is
\[
 \frac{p-1}{p^3}p^t\sum_{d=0}^{n-1}p^{(t-3)d}
 +p^{un}\sum_{d=n}^{m-1}p^{(v-3)d}D_v(m-d)
 +p^{un+(v-3)m}.
\]
Here
\[
 D_v(k)=p^v\bigg[\frac{p-1}{p^2}
      +\frac{p-1}{p^3}
        \bigg(p^{1-k+v\lfloor k/2\rfloor}
              +\sum_{1\le j<k/2}\frac{p-1}{2p^{2j}}(2p^j)^v\bigg)\bigg].
\]
Indeed for \(d<n\) the primitive polynomial must have the two different residue roots \(0,\infty\); this has unconditional primitive mass \((p-1)/p^3\) and gives \(p^{d+1}\) representatives at each endpoint. For \(n\le d<m\) the shallow endpoint is full and the deeper one can read a simple or a double residue root. The unconditional primitive masses in one endpoint chart are \((p-1)/p^2\) and \((p-1)/p^3\) for these two cases. The simple root gives \(p\) representatives at residual precision \(k\). In the double-root case, complete the square in the endpoint ball. The new constant is Haar in \(p\mathbb Z_p\); if it vanishes modulo \(p^k\) there are \(p^{\lfloor k/2\rfloor}\) square roots in the ball, and at even valuation \(2j<k\) with square leading unit there are \(2p^j\). Each such root class yields \(p\) endpoint representatives, since \(z\mapsto pz\) forgets the final digit. Lastly \(d\ge m\) makes both counts full. This proves the formula, including \(k=1\).

## Exactly cubic, with one copy shallow and two copies deep

For \(v=2\) the bracket for the double root has no parity remainder: at even \(k\) the zero term is \(p\), at odd \(k\) it is \(1\), and the summation contributes the difference. Thus \(D_2(k)=(p-1)^2k/p+2(p-1)/p\). Writing \(\Delta=m-n\), the intermediate sum at \((u,v)=(1,2)\) is
\[
 \sum_{e=0}^{\Delta-1}p^{-e}D_2(\Delta-e)
 = (p-1)\Delta+1-p^{-\Delta},
\]
by the one-step recurrence of this geometric sum. Together the three terms give \((p-1)m+1\), independent of the shallow depth.

The first term, weight \((p-1)n\), always gives both infinite branches. In the intermediate term both infinite branches occur only when the primitive reduction has the two different roots, giving total true weight \(1-p^{-\Delta}\). In the last term the unexposed Haar polynomial has two infinite endpoint branches with probability \((p-1)/(p^3-1)=1/(p^2+p+1)\). Thus its true contribution is \(p^{-\Delta}/(p^2+p+1)\). Subtracting, the Haar false-positive weight is \((p-1)\Delta+(1-1/(p^2+p+1))p^{-\Delta}\). For actual level-11 primes the nonscalar determinant sector has weight \(3/4\) and both counts identically one with both branches genuine; the Haar sector has weight \(1/4\) at \(p=5\), as in the previous joint law. The total prime moment is \(m+1\) and the stated exact fraction follows.

More generally at \(u+v=3\) and fixed ratio \(m/n\to a>1\), the false-positive weight fraction tends to zero if the deeper power \(v<2\): \(D_v(k)\) is bounded and the intermediate geometric sum is bounded. It tends to one if \(v>2\): the double-root contribution at \(d=n\) grows at least \(p^{(v/2-1)(m-n)-O(1)}\), whereas the total true contribution is \(O(n)\) (every intermediate true contribution comes from the simple split pair). At \(v=2\) the weighted common coefficient depth divided by \(n\) tends to uniform on \([0,1]\) with weight \(1/a\), plus an atom at \(1\) with weight \(1-1/a\); within the intermediate term \(d-n\) has an exponentially bounded weighted tail. Thus a second threshold appears *inside* the same total critical power when the two precisions are different.

## Exact finite replay

~~~js

function replay(p,n,m){
 const pn=p**n,pm=p**m; let s=0n,linear=0n;
 for(let b=0;b<pm;b++)for(let e=0;e<pm;e++)for(let c=0;c<pm;c++){
    let L=0,R=0;
    for(let z=0;z<pn;z++){const y=p*z;if((b*y*y+e*y-c)%pn===0)L++;}
    if(!L)continue;
    for(let z=0;z<pm;z++){const y=p*z;if((b+e*y-c*y*y)%pm===0)R++;}
    s+=BigInt(L*R*R);linear+=BigInt(L*R);
 }
 const den=BigInt(pm)**3n;
 if(s!==BigInt((p-1)*m+1)*den ||linear!==den)throw Error([p,n,m,String(s)]);
 return {p,n,m,numerator:String(s),denominator:String(den)};
}
console.log([replay(3,1,3),replay(3,2,3),replay(5,1,2),replay(5,2,2)]);

~~~
