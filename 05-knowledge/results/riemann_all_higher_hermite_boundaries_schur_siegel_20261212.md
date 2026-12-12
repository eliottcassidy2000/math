# Every higher Hermite equality boundary has a pure optimizer

**Proved.** At every fixed Hermite boundary of degree m≥5, the fixed-size odd-activation problem eventually has no mixed optimum and no tie. An exact integer recurrence decides between putting width m in every small layer and putting width m+1 in every small layer. Together with [Ramanujan's degree-four result](https://github.com/eliottcassidy2000/math/commit/3a8bd7cf5f1d7df957f23a19ab46abb86157630d), this resolves the centered equality window from degree four onward. Degrees two and three genuinely differ: the earlier [first-two-boundary analysis](https://github.com/eliottcassidy2000/math/commit/0fc92b7a7ca458365887f0dcbe882d31f066f359) has lattice ties or mixed optima.

Fix m≥5 and r≥2. Choose a uniform k-subset from n labeled ports, with k≡r mod 2, and maximize the probability that each of r nonempty complete layers receives an odd number of ports. Let x be the largest zero of the probabilists' Hermite polynomial H_m. On any admissible sequence with n→∞ and h=n−2k+1=x√n+o(1), put N=n−1 and compute

    P_0=1, P_1=h,
    P_(j+1)=h P_j−j(N−j+1)P_(j−1).

For sufficiently large n the unique unordered optimal profile has one reservoir and r−1 equal small widths: **m if P_m<0, m+1 if P_m>0**. Here |P_m|→∞. The theorem is for fixed m,r, and this proof does not give an effective cutoff.

## The reduced numerator takes each fixed value only finitely often

Write m=2d+ε, ε∈{0,1}, and P_m=h^ε Q_m(Y,N) with Y=h². The recurrence shows that Q_m is a polynomial in integers of total degree d; parity removes the odd power of h. Give h weight 1 and N weight 2 in the original recurrence. Retaining only the leading terms replaces j(N−j+1) by jN, exactly the Hermite recurrence with parameter N. Consequently the leading ordinary homogeneous form of Q_m is

    F_m(Y,N)=N^d G_m(Y/N),  where  H_m(u)=u^ε G_m(u²).

This is the step that allows one argument for whole families, not just a fixed elliptic equation.

**If m≥6**, then d≥3. Schur's irreducibility for the reduced classical Hermite polynomials implies that G_m is irreducible over Q. Indeed a factorization in u² would factor the reduced classical Hermite polynomial, after rescaling the square variable by the rational factor 2. See [Laishram–Shorey on the Hermite–Laguerre cases](https://doi.org/10.1016/j.jnt.2016.01.003). Since G_m is monic, its homogenization has no factor N, so F_m is irreducible over Q too. For an arbitrary integer c the leading form of Q_m−c is F_m; a factorization over Q would factor F_m. Therefore every level Q_m=c is Q-irreducible.

If this curve is not geometrically irreducible, its rational points lie in intersections of distinct conjugate components, which are finite. Otherwise look at the projective line at infinity: in the chart N=1 its intersections are exactly the d simple roots of G_m. They are distinct because the positive roots of H_m are simple, and each is a smooth point of the projective closure since the derivative in Y is nonzero there. Thus the smooth projective model loses at least three points at infinity. [Siegel's integral-point theorem, in its three-points-at-infinity form](https://arxiv.org/abs/0907.2097), gives finitely many integer pairs (Y,N) at this level, regardless of the genus. The argument applies to every fixed c, not only to the exact-zero levels of Krawtchouk polynomials. For degrees 6 and 7 the two leading cubics already give a direct check: G_6=t³−15t²+45t−15 and G_7=t³−21t²+105t−105 are both Eisenstein at 3.

**If m=5**, the reduced degree is two, so two points at infinity alone do not suffice. Instead keep the condition Y=h². The exact formula is

    Q_5 = h⁴+(20−10N)h²+15N²−50N+24.

At Q_5=c, completing the square gives

    (15N−5h²−25)² = 10h⁴−50h²+265+15c.

The quartic can have a repeated root only at h=0 or h²=5/2, requiring respectively c=−53/3 or c=−27/2. Neither level is integral. Each integral level is therefore a nonsingular genus-one equation on its smooth projective model, and Siegel again gives finiteness. In particular there is **no integral singular family** at degree five; this is different from the singular but parity-inadmissible Pell family at degree four.

Each bounded interval contains finitely many integral c. It follows that |Q_m|→∞ along every unbounded sequence of integer (h,N) with h positive, and thus |P_m|→∞ on the boundary sequence. This conclusion does not require a uniform quantitative bound for points on the individual curves.

## Why it decides the optimizer

Write R_l(k;n) for the mean product of l signs drawn without replacement from n signs with k negatives. Sampling the extra sign first gives the exact identity

    R_m(k;n)−R_(m+1)(k;n)=(2k/n)R_m(k−1;n−1)
                         =(2k/n)P_m/(N)_m.

In the second equality (N)_m is the falling factorial. The recurrence for P_m follows as well by differentiating the binomial generating function for the unnormalized character. Choose the largest layer as reservoir. The parity score, apart from the common factor 2^(1−r), is the alternating sum of R_l over subsets of the other layers, with l their combined width.

Use [Euler's uniform character estimates](https://github.com/eliottcassidy2000/math/commit/fcc460988a381d474866ddb0364dec34b710bf62). At h=x√n+o(1) all widths below m have an unfavorable leading singleton character, and the smallest such width dominates all terms of larger size, ruling them out. In the remaining profiles, the width-m and width-(m+1) singleton contributions both have leading positive score H'_m(x)n^(−(m+1)/2); widths≥m+2 and union terms are smaller at that scale. Here the m-width term uses (n−2k)/√n=x−1/√n+o(1/√n), while the next Hermite term uses H_(m+1)(x)=−H'_m(x). Large width sums can be complemented; the complemented sum contains the reservoir of width at least n/r, so the resulting terms are exponentially small. Thus eventual maximizers have only m and m+1 as small widths.

Every nonsingleton union has at least 2m ports or an exponentially small complemented contribution, so the entire nonsingleton score is O_(m,r)(n^−m), uniformly. Changing the count of width-m layers by one changes the singleton score by −(2k/n)P_m/(N)_m. Because |P_m| diverges, that one integer wins over the full nonsingleton score difference. The optimum is pure and unique, with the indicated sign. The inference concerns layer profiles, not which individual port labels realize a profile.

## Archive draws and limits

- [The pinned magic-square seam](https://github.com/eliottcassidy2000/math/commit/233601c83c3de2f91ed284c792c321696a123d3c) distinguishes a real affine symmetry from the square locus; its signed progression is a ordering of (−1,5,−7). The degree-five calculation likewise has to keep the square condition Y=h². It is not a result about magic squares or an identification of signed triples with odd-activation layers.
- [The LRC boundary collar](https://github.com/eliottcassidy2000/math/commit/931811bbad6b03aabd279cccddf49643c984dbb8) isolates a bounded remainder against a leading margin. Here the finite collar comes from finitely many integral points for each bounded numerator rather than from an explicit decorrelation cutoff. Neither result proves the full lonely runner conjecture.
- [The semiprime square-root seam](https://github.com/eliottcassidy2000/math/commit/055aa842cc4593f7263c4a2b98608baaa3affa1e) is another example with a continuous threshold at the square-root scale and a discrete underlying model. Its operator threshold does not replace the arithmetic level-set argument here.

## Exact replay

The script verifies 8,939 adjacent identities against direct binomial coefficients, then checks 62,612 candidate mixed profiles at m=5,…,18. It records 58 finite tests where the asymptotic sign rule does not already give the unique winner in the restricted profile comparison, so the sign rule should not be stated without an eventual qualifier. The finite replay is not the arithmetic proof.

```js
function numer(h,N,L) {
 h=BigInt(h);N=BigInt(N);const p=[1n,h];
 for(let j=1;j<L;j++)p.push(h*p[j]-BigInt(j)*(N-BigInt(j)+1n)*p[j-1]);
 return p;
}
function bin(n,k) {
 if(k<0||k>n)return 0n;let a=1n;
 for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);
 return a;
}
function H(x,m){let a=1,b=x;for(let j=1;j<m;j++)[a,b]=[b,x*b-j*a];return b;}
function root(m){let hi=2*Math.sqrt(m)+1,low=hi;while(H(low,m)>0)low-=.005;for(let x=0;x<49;x++){const mid=(hi+low)/2;if(H(mid,m)>0)hi=mid;else low=mid;}return hi;}
function replay(){
 let adjacent=0,coeff=0,profiles=0,finite=0;
 const exceptions=[],zero=[];
 for(let m=5;m<=18;m++){
  const x=root(m);let minNonzero=null;
  for(let h=45;h<=230;h++){
   const n0=Math.round((h/x)**2);
   for(let n=n0-3;n<=n0+3;n++){
    const k=(n-h+1)/2;if(!Number.isInteger(k)||k<1||k>n||n<=4*(m+1))continue;
    const N=BigInt(n),s=BigInt(n-2*k),h0=BigInt(h),N0=N-1n,L=4*(m+1);
    const p=numer(s,N,L),P=numer(h0,N0,m)[m];
    if(p[m]*(N-BigInt(m))-p[m+1]!==2n*BigInt(k)*P)throw Error("adjacent");
    let c=0n;for(let j=0;j<=m;j++)c+=(j%2?-1n:1n)*bin(k-1,j)*bin(n-k,m-j);
    let fact=1n;for(let j=1;j<=m;j++)fact*=BigInt(j);
    if(fact*c!==P)throw Error("coefficient");adjacent++;coeff++;
    if(m===5){
     const Q=h0**4n+(20n-10n*N0)*h0*h0+15n*N0*N0-50n*N0+24n;
     if(P!==h0*Q||(15n*N0-5n*h0*h0-25n)**2n!==10n*h0**4n-50n*h0*h0+265n+15n*Q)throw Error("quartic");
    }
    if(P===0n)zero.push([m,h,n,k]);
    if(P!==0n&&(minNonzero===null||minNonzero>(P<0n?-P:P)))minNonzero=P<0n?-P:P;
    const fall=[1n];for(let j=0;j<L;j++)fall.push(fall.at(-1)*(N-BigInt(j)));
    for(let t=1;t<=4;t++){
     if((t+1-k)%2)continue;
     const score=[];
     for(let j=0;j<=t;j++){
      let a=0n;for(let i=0;i<=j;i++)for(let b=0;b<=t-j;b++){
       const ell=i*m+b*(m+1);
       a+=(i+b)%2?-bin(j,i)*bin(t-j,b)*p[ell]*(fall[L]/fall[ell]):bin(j,i)*bin(t-j,b)*p[ell]*(fall[L]/fall[ell]);
      }
      score.push(a);profiles++;
     }
     const win=score.flatMap((v,j)=>score.every(w=>v>=w)?[j]:[]);
     if(P&&String(win)!==String([P<0n?t:0])){finite++;if(exceptions.length<8)exceptions.push([m,h,n,t,String(P),win]);}
    }
   }
  }
 }
 return {adjacent,coeff,profiles,finite,exceptions,zero};
}
console.log(JSON.stringify(replay()));
```
