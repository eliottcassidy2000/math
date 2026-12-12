# Three prime clocks on the wrapped transitive pair: four quadratic branches

Wrap the transitive tournament with two vertices repeatedly by inserting sentinels $a,b$ with $a\to T\to b\to a$. Let $H_j$ be its Hamilton path count at wrap depth $j$. The [dyadic theorem](https://github.com/eliottcassidy2000/math/commit/3ee9787bd676ae429baf9c9569aa903d94357658) and [joint binary–ternary theorem](./hardy_two_sentinel_joint_dyadic_ternary_clock_20261212.md) say that the nested family can hit any pair with first coordinate $5\bmod16$ and second a 3-adic unit. Here we compute precisely the additional constraint at prime 5. Unlike the repository's [fixed-order high-digit construction](https://github.com/eliottcassidy2000/math/commit/e4d42b60853a410cc9c4f3b4070880ff088c158c), the single parameter here is **nested wrapper depth**.

**Theorem.** Fix a pair of compatible height residues modulo $2^b,3^k$, with $b\ge7,k\ge2$. These determine a unique phase $j\bmod24$ on the eventual orbit. In that phase the attainable 5-adic congruences at every finite precision are:
- For 20 phases, every lift of the phase's fixed residue modulo 5.
- For phases $5,11,17,23$, exactly the reductions of $C_j+25u_j(\mathbb Z_5)^2$. Here $C_j$ is the unique critical height of that phase, and one can take $u_j=4,2,1,3$, respectively. The critical heights modulo 625 are $182,531,3,34$, respectively.

Thus the first quinary digit is never independent of the fixed binary and ternary targets. In four phases the second digit is also locked and the remaining constraint is a square-class condition, not a smaller free congruence class. All four exceptional phases have odd wrap count and so lie on the $2\bmod3$ side. This is a theorem for the wrapped transitive pair and eventual finite congruences, not for arbitrary seeds or the unwrapped cellular automaton.

## Stable phase at 5

The port polynomial of the transitive pair is $x^2$. On continuous 5-adic functions use the same operator $Af(x)=x^2f(x)+x(f(x+1)-f(x-1))$. Modulo 5, $Af$ vanishes on multiples of 5. On functions with that vanishing property the remaining inputs split into four-site blocks between adjacent multiples of 5. In a block the matrix is
~~~
[1 1 0 0]
[3 4 2 0]
[0 2 4 3]
[0 0 1 1]
~~~
and its 24th power is identity over $\mathbb F_5$ (the replay multiplies it directly). Thus $A^{25}=A\bmod5$, $U=A^{24}$ is idempotent modulo 5, and its powers $U^{5^m}$ converge to a commuting projection as in the ternary proof, replacing the binomial exponent 3 by 5. On the saturated stable image, $U=I+5B$ for an integral bounded operator $B$. On the complementary image, $A$ maps into five times that image by the congruence $A^{25}=A$. Thus $j\ge\ell$ suffices to remove the transient modulo $5^\ell$.

Put $g=\Pi(x^2)$ and, in each phase $j\in[0,23]$, use $F_j(s)=(A^{48+j}U^s g)(1)$. The warm time 48 is a whole number of phases and only parametrizes the same eventual branch. The binomial expansion
~~~
F_j(s) = sum_{r>=0} 5^r binom(s,r) (A^(48+j) B^r g)(1)
~~~
defines a restricted power series in $s\in\mathbb Z_5$: the ordinary-coefficient valuation of its $r$th summand is at least $r-v_5(r!)$, which grows without bound.

The first difference of $F_j$ at 0 divided by 5, reduced modulo 5, is the following row, aligned with the phase's observable first digit. Index from zero:
~~~
height mod 5:       102422301211403133204344
first difference/5: 121140313320434410242230
~~~
For a nonzero entry of the second row, $(F_j(s)-F_j(0))/5$ is a nonzero linear map modulo 5. Its integral restricted series gives unique Hensel lifts for every target, proving the regular branches.

For a zero entry, $G_j(s)=(F_j(s)-F_j(0))/25$ is an integral restricted series. Modulo 5 the linear and quadratic data are exact:
 
| phase | $F_j(0)\bmod 25$ | coeff. of $s$ in the binomial basis | coeff. of $\binom{s}{2}$ |
|---:|---:|---:|---:|
| 5 | 7 | 2 | 3 |
| 11 | 6 | 0 | 4 |
| 17 | 3 | 0 | 2 |
| 23 | 9 | 2 | 1 |

Here the coefficients are first and second ordinary finite differences divided by 25. Terms $r\ge3$ vanish modulo 5 after division, since $r-v_5(r!)-2\ge1$. In each row the quadratic's leading coefficient is the stated $u_j\bmod5$. Its derivative has one simple root, which lifts to a unique critical parameter $s_*$. Expanding about it gives $G_j(s_*+t)-G_j(s_*)=u_jt^2 W(t)$ with $W$ an integral restricted series congruent to 1 modulo 5. It has a square root congruent to 1 by the convergent binomial expansion; then $t\mapsto t\sqrt{W(t)}$ is a bijection of $\mathbb Z_5$, since its difference from identity is an integral 5-Lipschitz contraction (a Lipschitz constant of at most $1/5$ in the 5-adic metric). This proves the exact square-basin description, with center $C_j=F_j(s_*)$.

## CRT and checks

For the pair seed the dyadic and ternary lower classes are $5\bmod16$ and ternary units respectively. The ternary target first sets wrap parity, then determines the half-time modulo $3^{k-1}$ by the ternary isometry. That parity's dyadic isometry determines half-time modulo $2^{b-4}$ by the dyadic theorem. These determine depth modulo 24 at the stated precisions. After writing depth as $48+j+24s$, their two constraints determine a class of $s$ modulo a number prime to 5. Every 5-adic parameter congruence is therefore attainable by choosing sufficiently large integer $s$ in that class. The converse follows by fixing those prescribed phases and staying past the transient. The replay checks the block matrix, all 24 phase entries, their four quadratic reductions, and all image sets modulo 625. On each singular branch the image contains 11 values modulo 625, with exactly one lying over its critical residue modulo 125; hence the table below also verifies the critical heights at precision 625.

| phase | critical height mod 125 | critical height mod 625 |
|---:|---:|---:|
| 5 | 57 | 182 |
| 11 | 31 | 531 |
| 17 | 3 | 3 |
| 23 | 34 | 34 |

```js
function step(f){
 const m=f.length;return f.map((v,x)=>((x*x*v+x*(f[(x+1)%m]-f[(x-1+m)%m]))%m+m)%m);
}
const mod=(x,m)=>(x%m+m)%m;
function power(x,k,m){let v=1;for(let j=0;j<k;j++)v=v*x%m;return v}
function start(m,k){return Array.from({length:m},(_,x)=>power(x,k,m))}
function warm(f,n){while(n--)f=step(f);return f}

const M=[[1,1,0,0],[3,4,2,0],[0,2,4,3],[0,0,1,1]];
const I=M.map((row,i)=>row.map((_,j)=>+(i===j)));
let L=I; const times=(a,b)=>a.map(row=>b[0].map((_,j)=>mod(row.reduce((s,z,k)=>s+z*b[k][j],0),5)));
for(let i=0;i<24;i++)L=times(L,M);
if(JSON.stringify(L)!==JSON.stringify(I))throw Error("block order");
const wanted={5:[7,2,3],11:[6,0,4],17:[3,0,2],23:[9,2,1]};
let a=warm(start(125,2),48), b=warm(a,24), c=warm(b,24), low="", dif="";
for(let j=0;j<24;j++){
 const x=a[1],y=b[1],z=c[1];low+=x%5;dif+=mod(y-x,25)/5;
 if(wanted[j]&&String([x%25,mod(y-x,125)/25,mod(z-2*y+x,125)/25])!==String(wanted[j]))throw Error(j);
 a=step(a);b=step(b);c=step(c);
}
if(low!=="102422301211403133204344"||dif!=="121140313320434410242230")throw Error([low,dif]);
let q=warm(start(625,2),48), sets=Array.from({length:24},()=>new Set());
for(let s=0;s<125;s++)for(let j=0;j<24;j++){sets[j].add(q[1]);q=step(q)}
for(let j=0;j<24;j++)if(sets[j].size!==(wanted[j]?11:125))throw Error([j,sets[j].size]);
for(const [j,x,y] of [[5,57,182],[11,31,531],[17,3,3],[23,34,34]]){
 const critical=[...sets[j]].filter(z=>z%125===x);
 if(String(critical)!==String([y]))throw Error([j,critical]);
}
```
