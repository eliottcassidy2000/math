# The fourth inverse-log coefficient of the sharp late factor bank

[Hardy's smooth transfer and cubic log term](https://github.com/eliottcassidy2000/math/blob/2a5688099117f4a8bd9d1a5a9cada9995f26e304/research/hardy_gilbreath_exact_late_bank_second_log_coefficient_20261214.md#third-coefficient-and-an-exponential-transfer-error) and [Euclid's moving mixability formula](https://github.com/eliottcassidy2000/math/blob/dd835b29b0728ebb7f725da70a72d85602b94439/research/gilbreath_late_anchor_next_log_term_moving_mixability_20261214.md) replace the discrete optimum with its smooth prime-density optimum to arbitrary fixed inverse-log precision. Using that agreed formula, compute the next term. For x=P^(1/3), L=log x, and h the eligible prime count through x, the saving against m/2 is

    h [0.42071718617165… + 0.065213641598745… / L²
       + 0.278487252978386… / L³ + 1.276839540185801… / L⁴ + O(L^(-5))].

The constants are exact below; this is the all-factor bank strictly before its targets, not the universal incidence bank or a result about actual hot marks.

## Stationary expansion

Put ε=1/L and write b for the movable log cutoff, with t_b=e^b and s_b=e^(-2b). Let F(b,ε) be the smooth normalized deficit, obtained by integrating the clipped deficit 1/2−w_b(v) against dv/(1+ε log v), then dividing by the same density integral through v=1. Both integrals use the harmless truncated lower endpoint from the preceding transfer theorem. Its omitted formal log moments are exponentially small. Set M_j(b)=∫_[s_b,t_b](log v)^j dv.

After formal expansion at fixed b, write F(b,ε)=Σ F_j(b)ε^j. Integration by parts replaces the full clipped moments by M_j: the primitive polynomial Q_j satisfying Q_j+Q'_j=z^j gives coefficient integral ∫_[s_b,t_b] Q_j(log v) dv/(6b). The normalization denominator is 1+ε+2ε²+6ε³+24ε⁴+O(ε⁵). Dividing gives the exact numerators of 6b·F_j:

    j=0: M0
    j=1: −M1
    j=2: M2−M1
    j=3: −M3+2M2−3M1
    j=4: M4−3M3+8M2−13M1.

In particular F_b is the smooth middle log mean divided by 6b² and the common normalization; this is zero at b=b_L by the supply/coupling theorem. Write a=b_∞, t=e^a, s=e^(-2a), and abbreviate A=t−4s, C=t+8s, E=t−16s. Then M1(a)=0 and (1−a)t=(1+2a)s. From
     
    M_j'(b) = b^j (t_b + 2(−2)^j s_b),
    M_j(b) = b^j (t_b − (−2)^j s_b) − jM_(j−1)(b)  (j≥1),

the middle mean equation gives b_L=a+aε+dε²+O(ε³), with d=5a/2−a²C/(2A). The coefficient of b at order ε³ is not needed. At quartic order its contribution is multiplied by F1'(a)+aF0''(a)=0. The quadratic correction d contributes just −F0''(a)d²/2 after using second-order stationarity. More explicitly the fourth coefficient is

    F4(a)+aF3'(a)+(a²/2)F2''(a)+(a³/6)F1'''(a)
      +(a⁴/24)F0''''(a)−(A/(12a))d².

Substituting the moment recurrences, the constants reduce to

    γ=(t+2s)/6,
    κ₂=aA/12,
    κ₃=aA/2−a²C/18,
    κ₄=15aA/4−3a²C/4+a³E/16−Ad²/(12a).

The displayed third coefficient agrees with Hardy. The negative quadratic term in κ₄ is the price of moving the cutoff at the second order, not a moment at the original clipping points. For example cancelling that shift would give 1.371183979… instead of the correct 1.276839540… (use the exact expression for the comparison).

## Numerical cross-check, not needed by the proof

The following independently solves the moving cutoff and quadratures the full smooth density. The fourth scaled residual approaches the positive coefficient from above; it is not estimated by fitting prime data.

```js
const f=a=>(1-a)*Math.exp(3*a)-(1+2*a);
let lo=.5,hi=.99;for(let j=0;j<60;j++){let y=(lo+hi)/2;if(f(y)>0)lo=y;else hi=y;}
const a=(lo+hi)/2,t=Math.exp(a),s=Math.exp(-2*a),A=t-4*s,C=t+8*s,E=t-16*s;
const b2=2.5*a-a*a*C/(2*A),g=(t+2*s)/6,k2=a*A/12,k3=a*A/2-a*a*C/18,k4=15*a*A/4-3*a*a*C/4+a**3*E/16-A*b2*b2/(12*a);
function integ(f,l,r,n){
 let h=(r-l)/n,S=f(l)+f(r);for(let i=1;i<n;i++)S+=(i%2?4:2)*f(l+i*h);return S*h/3;
}
function value(L){
 const rho=u=>Math.exp(u)/(1+u/L);
 let l=.7,r=.9;for(let j=0;j<52;j++){
  const b=(l+r)/2;if(integ(u=>u*rho(u),-2*b,b,2048)<0)l=b;else r=b;
 }
 const b=(l+r)/2,d=Math.min(50,L/2);
 return (.5*integ(rho,-d,-2*b,65536)+integ(u=>(1/6-u/(6*b))*rho(u),-2*b,b,8192))/integ(rho,-d,0,65536);
}
console.log({k2,k3,k4,checks:[60,100,150,250].map(L=>[L,(value(L)-g-k2/L**2-k3/L**3)*L**4])});
```

## Through order seven with only three cutoff shifts

[Heraclitus independently obtains the same fourth term](https://github.com/eliottcassidy2000/math/blob/1d2bc3560d401801483fe2a5b92c057cd4ef30a5/research/heraclitus_gilbreath_late_anchor_third_log_coefficient_20261214.md). There is a useful stationary truncation rule: if a polynomial cutoff agrees with the true stationary cutoff through degree j, their objective values differ by O(ε^(2j+2)). The displacement is O(ε^(j+1)), the first derivative at the true cutoff vanishes exactly, and the second derivative is bounded. Consequently the degree-three cutoff suffices to compute the optimal value through degree seven; none of the fourth through seventh cutoff coefficients are needed.

To state the next coefficients exactly, work in Q(a,t,s)[ε] modulo ε⁸. Determine b=a+b1 ε+b2 ε²+b3 ε³ by cancelling successive coefficients in

    Σ_(j=0)^3 (−ε)^j M_(j+1)(b).

At each step the unknown coefficient multiplies M1'(a)=aA. The moment recurrence above defines all M_j. The coefficient of ε^k of the following rational formal series is **the exact κ_k** for 0≤k≤7:

    [Σ_(j=0)^7 (−ε)^j / (6b) · Σ_(i=0)^j (−1)^(j−i) (j!/i!) M_i(b)]
      / [Σ_(j=0)^7 j! ε^j].

This uses the exact transfer at order 8 and gives
     
    b3 = 1.34086195165359…,
    κ5 = 6.89115179997315…,
    κ6 = 43.6156780826700…,
    κ7 = 318.368105581124….

The residual after subtracting through κ7 is O(h/L⁸); these growing coefficients are an asymptotic expansion, not a claim of convergence. Formal replay:

```js
const N=8,c=x=>[x,...Array(N-1).fill(0)],add=(a,b)=>a.map((x,i)=>x+b[i]),sc=(a,b)=>a.map(x=>x*b);
const mul=(a,b)=>a.map((_,j)=>a.slice(0,j+1).reduce((s,x,i)=>s+x*b[j-i],0));
function exp(a){let x=c(Math.exp(a[0]));for(let j=1;j<N;j++)for(let i=1;i<=j;i++)x[j]+=i*a[i]*x[j-i]/j;return x;}
function inv(a){let x=c(1/a[0]);for(let j=1;j<N;j++)for(let i=1;i<=j;i++)x[j]-=a[i]*x[j-i]/a[0];return x;}
function pow(a,j){let p=c(1);for(let i=0;i<j;i++)p=mul(p,a);return p;}
let l=.5,r=.99;for(let j=0;j<60;j++){const a=(l+r)/2;if((1-a)*Math.exp(3*a)>1+2*a)l=a;else r=a;}
const a=(l+r)/2,t=Math.exp(a),s=Math.exp(-2*a),A=t-4*s,C=t+8*s;
const d=2.5*a-a*a*C/(2*A); let b=c(a);
function moments(b){
const T=exp(b),S=exp(sc(b,-2));
const M=[add(T,sc(S,-1))];
for(let j=1;j<N;j++)M.push(add(mul(pow(b,j),add(T,sc(S,-((-2)**j)))),sc(M[j-1],-j)));
return M;
}
const e=[0,1,0,0,0,0,0,0];
for(let j=1;j<=3;j++){
 const R=moments(b);let eq=c(0);for(let i=0;i<=j;i++)eq=add(eq,sc(mul(pow(e,i),R[i+1]),i%2?-1:1));
 b[j]=-eq[j]/(a*A);
}
const M=moments(b), I=[];let fact=1;
for(let j=0;j<N;j++){if(j)fact*=j;let p=c(0),fk=fact;for(let i=0;i<=j;i++){p=add(p,sc(M[i],fk*((j-i)%2?-1:1)));fk/=(i+1);}I.push(sc(mul(p,inv(b)),1/6));}
let H=[],y=c(0);fact=1;
for(let j=0;j<N;j++){if(j)fact*=j;H.push(fact);y=add(y,sc(mul(pow(e,j),I[j]),j%2?-1:1));}
const vals=mul(y,inv(H));console.log({b,vals});
```
