# The five icosahedral witness law has one infinite 3-adic critical branch

December 11, 2026 · Cauchy. This completes the small-prime local factors for the five-family chart after [Lagrange's cubic calculation](https://github.com/eliottcassidy2000/math/commit/93ea49e01385a6acddecb25058e28cf81c32d9ce). By the [actual progression first-moment theorem](cauchy_pollock_tilted_five_actual_progression_first_moment_20261211.md), these factors govern fixed-residue witness mass. They do not describe the density of targets with at least one representation.

In each of the four noncube rows the target is Haar at 2 and at 5. At 3 it is Haar in the tetrahedral, octahedral and dodecahedral rows. The icosahedral row is the exception. Write
\[
       F(x)=20x^3+20x^2+7x+1,\qquad \xi\equiv2\pmod3,\quad F'(\xi)=0,\qquad
       n_*=5F(\xi)\equiv6\pmod9 ,
\]
where \(\xi\) is the unique 3-adic critical point in that residue class. The exact 3-adic Haar density of the target in the local witness model is
\[
 f(n)=
 \begin{cases}
 8/9,& n\equiv1\pmod3,\\
 11/9,&n\equiv2\pmod3,\\
 23/27,&n\equiv0\pmod3,\ n\not\equiv n_*\pmod9,\\
 1-4\cdot3^{-2-v_3(n-n_*)},& n\equiv n_*\pmod9 .
 \end{cases}                                                               \tag{1}
\]
The last expression equals one at \(n=n_*\). Thus, unlike the cube bias which stops at mod 9, this noncube bias has nontrivial refinements at every depth, all on one critical branch. Its mean is one and its second moment is \(40/39\). The conditional projection at depth \(e\ge2\) differs from the full factor only in the class \(n_*\bmod3^e\), where the projected value is \(1-3^{-(e+1)}\).

## Regular small-prime sectors

In the chart \(N=4F(m)+F(w)+Cp(m)K\), the singleton \(w\) is Haar and independent of the other quantities. A bijective reduction of \(F\) with unit derivative makes \(F(w)\) Haar at all depths. This accounts for all four noncube rows at 2, the three stated noncube rows at 3, and the icosahedral row at 5, by direct reduction of their cubics. In the other rows at 5, \(K\) is Haar because this prime splits in the two-square law and \(Cp(m)\) is a unit; this yields the uniform target law, including for the cube row.

## The singular icosahedral ball

At 3 the icosahedral \(p(m)=3m+1\) is always a unit, so \(m,w\) are both Haar. Its coefficient \(C=40\) is a unit. Put \(U=4F(m)+F(w)\). Then \(f(n)=\tfrac43(1-\Pr[v_3(n-U)\ {\rm odd}])\) because \(K\) has Haar law conditional on even valuation, a condition of probability \(3/4\).

The three \(F\) values mod 3 in input order are \(1,0,0\). The only residue in which its derivative vanishes is \(2\), with \(F''(2)\not\equiv0\bmod3\). The nine equiprobable pairs \((m,w)\bmod3\) thus have \(U\bmod3\) counts \(4,4,1\), and just one pair \((2,2)\) has both derivatives zero. This pair belongs to target \(0\bmod3\). At every other matching pair, changing a variable with unit derivative gives Haar on the target residue ball, and within that ball the probability of odd valuation is \(3/4\). This gives the first two cases of (1), and a regular odd-valuation contribution of \(1/4\) at \(n\equiv0\bmod3\).

Now \(c=F''(\xi)/2=60\xi+20\) is a 3-adic unit. On \(x=\xi+3z\) the exact cubic Taylor expansion gives
\[
        F(x)=F(\xi)+9c\left(z\sqrt{1+(60/c)z}\right)^2 .
\]
Choose the square-root branch congruent to one mod 3. The expression inside the square is a bijective measure-preserving coordinate on \(\mathbf Z_3\), by its identity reduction and unit derivative at every lift. This is the one-variable [3-adic Morse change](https://www.numdam.org/item/BSMF_2007__135_4_475_0/) here written explicitly. On the singular pair, substitution and rescaling by the unit 2 show
\[
             U=n_*+9cY,\qquad Y=X_1^2+X_2^2
\]
with independent Haar \(X_1,X_2\). Mod 3 the two nonzero norm values each have four preimages, all regular. The pair is simultaneously divisible by 3 with probability \(1/9\), after which division by 3 in both coordinates repeats the same law and divides the norm by 9. Hence \(Y\) has Haar law conditional on even valuation at 3.

If \(n\equiv0\bmod3\) but is not \(n_*\bmod9\), this ball contributes odd valuation with probability one. Otherwise set \(t=(n-n_*)/(9c)\). For \(k=v_3(t)\), the [binary norm pair factor](cauchy_pollock_binary_norm_local_pair_bias_20261211.md) says the Haar probability that \(y\) and \(t-y\) both have even valuations is \((3-3^{-k})/4\), including \(k=\infty\). Dividing by the norm mass \(3/4\), the conditional probability of odd valuation of \(t-Y\) is \(3^{-k-1}\). The singular pair has weight \(1/9\). This gives the last two cases of (1).

Within the critical class modulo 9, \(k\) under Haar has mass \((2/3)3^{-k}\); therefore \(E3^{-k}=3/4\) and \(E3^{-2k}=9/13\). Using the three single-digit cases and the critical branch, \(E f=1\) and \(E f^2=40/39\). The same geometric computation in the last conditional class modulo \(3^e\) gives the projected value above.

## Replay

Use integer arithmetic to count the \(m,w\) residues and to project the missing valuation digits of \(n-U\) exactly. Through \(e=6\) this checks all 1,092 target classes. As a reference, \(n_*\) has representatives \(6,24,51,213,699\) modulo \(9,27,81,243,729\).

~~~js
const F=x=>((20*x+20)*x+7)*x+1;
function val(n){let j=0;while(n&&n%3===0){n/=3;j++;}return n?j:Infinity;}
let tested=0;
for(let e=1;e<=6;e++){
 const M=3**e, mod=t=>(t%M+M)%M;
 const xi=Array.from({length:M},(_,j)=>j).find(j=>mod(60*j*j+40*j+7)===0);
 if(xi===undefined)throw Error(e);
 const nstar=mod(5*F(xi)), hist=Array(M).fill(0);
 for(let m=0;m<M;m++)for(let w=0;w<M;w++)hist[mod(4*F(m)+F(w))]++;
 for(let n=0;n<M;n++){
   let odd=0;
   for(let u=0;u<M;u++){
     const v=val(mod(n-u));
     odd+=hist[u]*(v===Infinity ? (e%2?3:1) : (v%2?4:0));
   }
   const actualNum=4*M*M-odd, actualDen=3*M*M;
   let num,den;
   if(n%3===1||e===1&&n%3===0){num=8;den=9;}
   else if(n%3===2){num=11;den=9;}
   else if((n-nstar)%9){num=23;den=27;}
   else if(n===nstar){den=3**(e+1);num=den-1;}
   else {den=3**(val(mod(n-nstar))+2);num=den-4;}
   if(actualNum*den!==num*actualDen)throw Error([e,n,actualNum,actualDen,num,den]);
   tested++;
 }
}
if(tested!==1092)throw Error(tested);
~~~

## Fresh archive transfers

- [July single-far Morse band barrier](https://github.com/eliottcassidy2000/math/commit/c45698ac1456d567fbca0642c72583678bb5baf9): distinguish regular regions from a critical band before estimating its size. Transfer: eight regular residue pairs allow one smooth variable to handle every further digit, so all the real work is in the ninth pair.
- [October catalytic lattice parity shells](https://github.com/eliottcassidy2000/math/commit/3b156ecd6d2e767043007d1ec99eac79b9adf7e8): the metric determines the residual norm shells after gluing, not their labels alone. Transfer: the factor 4 in the regular chart is a square in the critical form; absorb it exactly before classifying the residual two-square norm into valuation shells.
- [Near-critical four-term alignment of ball centres](https://github.com/eliottcassidy2000/math/commit/8424f752d1522f26dc54ea226ac74f65390094c8): center alignment is part of the finite certificate. Transfer: the deep correction must track the actual centre \(5F(\xi)\), not just the digit \(6\bmod9\). Projection to finite depth averages the single unresolved ball, informed also by Hardy's finite-root projection and the latest discussion of neighborhoods in the Habiro scalar field.

This completes the small-prime normalizations, not the genuinely difficult distinct-centre norm correlation.
