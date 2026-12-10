# A singular tangent-zero clock has an exact local square image

**Status:** proved for the irreducible quartic clock model at $p\ge5$. Extends the [norm-shadow zero gate](chan_pak_graft_norm_clock_zero_shadow_20261210/README.md) and [Hadamard's joint ovoid test](chan_pak_graft_norm_clock_zero_shadow_20261210/OVOIDS.md) from first-order regularity to the entire lifted image of a singular tangent stripe. The singular example below is an auxiliary recurrence, not a claim that S225 has such a prime.

Let $F=\mathbf F_{p^4}$, $E=\mathbf F_{p^2}$, and choose $\omega\in E^\times$ of trace zero over $\mathbf F_p$. Let $K$ be an integral quartic clock matrix with irreducible reduction, and let $P$ be a period of $K\bmod p$. Identify its reduction with multiplication on $F$ and let $\delta\in F$ be the multiplier of $(K^P-I)/p\bmod p$. This commutes with $K$ and is therefore a field multiplication in the irreducible module. Consider a time phase $j_0+P\mathbf Z_p$ whose initial point is a count-zero tangent point of a norm-neutral ovoid, and write $h$ for the scalar readout.

* If $\operatorname{Tr}_{F/E}\delta\notin\mathbf F_p$, the tangent zero is always regular, independently of the seed or the tangent point. Its phase fills $h(j_0)+p\mathbf Z_p$.
* If $\operatorname{Tr}_{F/E}\delta\in\mathbf F_p$ but $\delta\notin\mathbf F_p$, the tangent zero is always singular to first order, and its phase has the **exact** image
$$
h(j_0)+p^2\bigl(F(t_0)+u\,\mathbf Z_p^{\,2}\bigr)
$$
for a unique normalized-phase critical point $t_0$ and a unit $u$. In particular it hits exactly $(p+1)/2$ of the possible lifts mod $p^3$ inside the fixed residue mod $p^2$, and the obstruction at higher levels is exactly a translated square condition.

These statements are per time phase and require its tangent point to be present. They do not replace the finite subgroup membership gate for count zero.

## The quadratic obstruction from the tangent pole

Write the trace output as $\operatorname{Tr}_{F/\mathbf F_p}(a z)$. At a tangent zero the pole is proportional over $\mathbf F_p^\times$ to $(a/\omega)^{p^2}$, so $az$ is a nonzero base scalar times $\omega^{-1}$ (the neutral tangent condition is $N_{F/E}(a)\in\mathbf F_p^\times$). Applying the clock increment once or twice therefore gives respective reductions proportional to
$$
\operatorname{Tr}_{F/\mathbf F_p}(\delta/\omega),\qquad
\operatorname{Tr}_{F/\mathbf F_p}(\delta^2/\omega).
$$
The functional $v\mapsto \operatorname{Tr}_{E/\mathbf F_p}(v/\omega)$ on $E$ has kernel $\mathbf F_p$, proving the first-order criterion. In the singular case put $\delta=c+\xi$, with $c=\operatorname{Tr}_{F/E}(\delta)/2\in\mathbf F_p$ and $\xi^{p^2}=-\xi$. Since $\delta$ is not scalar, $\xi\ne0$ and $\xi^2\in E\setminus\mathbf F_p$: if the square belonged to $\mathbf F_p$, both roots of its quadratic would already lie in $E$, contradicting $\xi\ne0$ with relative trace zero. Thus $\operatorname{Tr}_{F/E}(\delta^2)=2c^2+2\xi^2$ is not in $\mathbf F_p$, and the second reduced difference is a unit.

## Exact lifting, not just one next digit

Write $K^P=I+pA$ and use the binomial series in phase time $t$. In the singular case the first phase difference is divisible by $p^2$, so define $F(t)=(h(j_0+Pt)-h(j_0))/p^2$. Its reduction is $Bt+C\binom{t}{2}$ with $C\in\mathbf F_p^\times$ from the previous calculation. For $p\ge5$ the coefficients of all terms of binomial degree $\ell\ge3$ vanish mod $p$ even after expansion into monomials, because $\ell-2-v_p(\ell!)\ge1$ and tends to infinity. Thus $F$ is a convergent restricted integral power series with quadratic reduction. Its derivative reduces to an affine polynomial with nonzero slope, so Hensel gives exactly one root $t_0\in\mathbf Z_p$.

Now $F(t_0+v)-F(t_0)=v^2u(v)$ for an analytic unit $u(v)$ with $u(v)\equiv u(0)\ne0\bmod p$. The map $v\mapsto v\sqrt{u(v)/u(0)}$ is identity plus a $p$-multiple of an integral restricted series, hence an isometry onto $\mathbf Z_p$. This proves the exact square image. All finite residues in that image occur at arbitrarily large integer phase times by density of the nonnegative integers mod every power. In the regular case the same binomial argument after dividing by $p$ gives a unit linear reduction and an isometry, as in the ordinary clock lift.

## Graft checks and a genuinely singular example

For the two S225 norm rejections at 383 and 479, representation in the polynomial basis of $X^4-27X^3-37X^2+31X-8$ gives relative trace vectors $(291,128,341,189)$ and $(156,409,75,304)$, respectively, for the full periods in the norm-shadow note. Neither is scalar. Thus any missing tangent root at those primes is a membership issue, not a singular derivative at a present tangent point.

For a singular auxiliary clock at $p=5$, use the unramified quartic lift of $\xi^4=2$, with $\omega=\xi^2$, and let $\alpha$ be the Teichmüller lift of $\bar\xi$ multiplied by $1+5\xi$. Irreducibility holds because 2 is nonsquare in $\mathbf F_5$ and $\omega$ has nonsquare norm $-2$ in the intermediate quadratic field. Set $h(j)=\operatorname{Tr}(\omega^{-1}\alpha^j)$, $j_0=0$, $P=5^4-1$. Then the phase is tangent, and $\delta=P\bar\xi$ has relative trace zero while nonscalar. Expanding the binomial gives $F(t)\equiv4\binom{624t}{2}=2t^2+2t\bmod5$, with exactly the three values $0,2,4$. This is a real occurrence of the quadratic phase alternative in a quartic clock.

## Replay

Checks the two S225 field calculations by polynomial modular powering and irreducibility, and the displayed auxiliary quadratic residues.

```js
const mod=(x,p)=>(x%p+p)%p, X=[0,1,0,0],one=[1,0,0,0],F=[-8,31,-37,-27,1];
function mul(a,b,p){let c=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p); for(let j=6;j>=4;j--)for(let i=0;i<4;i++)c[j-4+i]=mod(c[j-4+i]-c[j]*F[i],p);return c.slice(0,4);}
function pow(a,e,p){let r=one;for(;e;e=Math.floor(e/2),a=mul(a,a,p))if(e%2)r=mul(r,a,p);return r;}
function gp(a,b,p){a=a.map(x=>mod(x,p));b=b.map(x=>mod(x,p));while(a.length&&!a.at(-1))a.pop();while(b.length&&!b.at(-1))b.pop();while(b.length){let u=1;while(mod(b.at(-1)*u,p)!==1)u++;for(let n=a.length-b.length;n>=0;n--){const t=mod(u*a[n+b.length-1],p);for(let i=0;i<b.length;i++)a[n+i]=mod(a[n+i]-t*b[i],p);}while(a.length&&!a.at(-1))a.pop();[a,b]=[b,a];}return a.length-1;}
function cert(p,P){
 const v=pow(X,P,p*p);
 if(!v.every((x,i)=>(x-one[i])%p===0))throw Error([p,"period"]);
 const d=v.map((x,i)=>mod((x-one[i])/p,p)),dp=pow(d,p*p,p),tr=d.map((x,i)=>mod(x+dp[i],p));
 return {p,P,d,tr};
}
const cases=[[383,21517662720,[291,128,341,189]],[479,17547724160,[156,409,75,304]]];
for(const [p,P,expected] of cases){
 const u=pow(X,p*p,p).map((y,i)=>mod(y-X[i],p));
 if(gp(F,u,p)!==0||pow(X,p**4,p).join()!==X.join())throw Error([p,"irreducibility"]);
 const c=cert(p,P);if(c.tr.join()!==expected.join())throw Error(c);
}
const example=Array.from({length:5},(_,i)=>mod(2*i*i+2*i,5));
if(new Set(example).size!==3)throw Error(example);
console.log({checks:cases.length,example});
```
