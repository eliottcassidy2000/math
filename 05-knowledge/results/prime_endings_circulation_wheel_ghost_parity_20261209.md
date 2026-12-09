# Four prime endings: the circulation chamber and the parity it cannot see

**PROVED:** the 24 circulation chambers and their three-cycle normal form; a robust 30/210-wheel thinning model with the observed direction; a second sign split *inside* odd square roots, now at 5. **FINITE-EXACT:** observed currents through twenty million, the wheel's positive Bernstein certificate, and ghost-cycle readouts. **CONDITIONAL:** the Lemke Oliver–Soundararajan asymptotic eventually selects the same chamber.

Inherit the [prime palette](prime_palette_residue_tree_20261116/README.md), [998001 marked decimal phases](decimal_998001_radix9_gray_tournament_clock_20261209.md), [the 2,4,6,8 twin tetrahedron](twin_sandwich_2468_tetrahedral_gate_20261209.md), [p²qr two-null examples](aliquot_220_820_double_null_log_zeta_20261209.md), [negative Collatz cycles in the 9–16–25 braid](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md), [3+1 tree and deficiency laws](ternary_parent_deficiency_shells_matrix_trijection_20261209.md), and [the 7/21 gap, THM-1370](../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). The old palette proves multiplication and residue capabilities for tournament counts; this work concerns a directed *transition* measure, not primality or multiplication of those counts.

## 1. Why there are three independent directions and always five paths

Write \(A,B,C,D=1,3,7,9\). Close any cyclic word in these labels and put \(J_{uv}=N_{uv}-N_{vu}\). At each vertex the row sum is zero. Choose any vertex as reference, and name the other three \(i,j,k\). The three readings \(J_{ij},J_{jk},J_{ki}\) freely determine the other three as differences. Nonzero edges therefore mean four numbers (these readings and 0) are pairwise distinct. The six zero walls are the braid arrangement of type \(A_3\), and the **24 chambers** are their strict orderings. Each is a different labeled orientation and the wall-adjacency graph is the four-letter permutohedron.

A full orientation carrying such a circulation is forced to be strong: a nontrivial one-way SCC cut would have a strictly positive net current. Conversely, in any strong tournament each arc belongs to a directed cycle; summing one unit of flow along each such witness gives positive weights on every arc. Integer positive conserved weights can be read as an actual cyclic word by an Euler tour with parallel edges. Thus these are **exactly** the 24 strong orientations on four labels. They all have five Hamilton paths by the four-vertex census (replay). In a strong five-vertex tournament the next available values are \(9,11,13,15\), not 7. This is the local 4-to-5 gap in the existing all-order result, not a new Chan–Pak proof. The ternary structure here is three independent anchored currents, not a count of children in the actual sequence of primes. Marginal ending frequencies are a different observer: adding loops changes them without changing \(J\).

For additional structure, decompose under ending negation \(n\), which swaps \(A,D\) and \(B,C\). Time reversal changes \(J\) to \(-J\). In the **reverse-negation invariant** plane write \(J_{AB}=J_{CD}=x\), \(J_{AC}=J_{BD}=y\). The remaining two reads are \(J_{BC}=x-y,\ J_{DA}=x+y\). With the missing negation-even mark \(e\), the general conserved current instead has
\[
 J_{AB}=x+e,\quad J_{CD}=x-e,\quad
 J_{AC}=y-e,\quad J_{BD}=y+e,\quad
 J_{BC}=x-y,\quad J_{DA}=x+y .
\]
The plane \(e=0\) has eight \(B_2\) chambers cut by \(x,y,x-y,x+y\). The **observed** chamber has \(x>y>|e|\). In that chamber the only directed simple cycles are \(ABCDA,ABDA,ACDA\), and their unique nonnegative weights are \(x-y,y+e,y-e\). Thus there are literally three circulation channels and a convenient distance-to-wall read, not six independent prime biases.

| Prime cutoff (omit \(2,3,5\) to fix the start at 7) | \(x\) | \(y\) | \(e\) | three cycle weights |
|---:|---:|---:|---:|---|
| \(10^4\) | 47.5 | 36.5 | 3.5 | 11, 40, 33 |
| \(2\cdot10^6\) | 3406 | 2659 | 30 | 747, 2689, 2629 |
| \(2\cdot10^7\) | 24013.5 | 18973.5 | −215.5 | 5040, 18758, 19189 |

Here omitting 3 is only a start convention (it is a legal final digit), and closing the word changes an individual unclosed current by at most one. Marginal counts at two million are \(37188,37255,37267,37220\); those differences are not the 6000-scale oriented edges. At twenty million the odd-under-negation mirror component \(x,y\) is still dominant, but the residual \(e\) has switched sign. This is finite data, not monotonicity.

## 2. A genuine wheel explanation, with a precise boundary at primes

Deleting a letter \(b\) between \(a,c\) replaces \(a\to b\to c\) by \(a\to c\). The current changes by the signed boundary of the triangle \(a,b,c\). This is true with repeated labels and under iterative deletion. Moving from a wheel \(Q\) to \(Q\ell\), \(\ell\nmid Q\), gives \(\ell\) copies and deletes exactly one lift per old wheel site. If no old adjacent gap is a multiple of \(\ell\), deletions are nonadjacent in the lifted wheel, so the exact current is
\[
                 J_{Q\ell}=(\ell-2)J_Q+J_Q^{(2)}
\]
where \(J_Q^{(2)}\) reads two steps ahead in the old period. Otherwise adjacent deleted strings must be contracted as strings; replacing them by independent triangles using the original neighbors is not valid. Reflection of a complete wheel by \(n\mapsto Q-n\) makes \(e=0\) exactly.

The \(2,3,5,7\) wheel, \(Q=210\), has all four endings equally often but gives \((x,y)=(4,1)\). At \(Q=30\), the unthinned pair \((1,0)\) is on the wall; the four-ending cycle alone (the \(Q=10\) wheel) also misses a diagonal. A quartet with start \(z\equiv1\bmod10\) and offsets \(0,2,6,8\) clears the \(2,3,5,7\) wheel exactly at starts \(11,101,191\bmod210\): mod 3 require \(z=2\), mod 7 allow \(2,3,4\). The first three such quartets are all actual primes, but infinitely many such starts are only sieve candidates. Closing one quartet makes the single \(ABCDA\) channel, never either triangle. The old \(\{2,4,8\}\) sandwich separates blocked flanks from powers at 2; the bridge \(6\) clears both flanks mod 3. That divisibility test is an input to deletion, not a description of the signed current by itself.

### Same chamber under every independent thinning rate of the full wheel

Repeat a wheel word of length \(m\) indefinitely, accepting each site independently with probability \(\theta>0\). Write \(t=1-\theta\). The expected current per underlying period is
\[
 \frac{\theta^2}{1-t^m}\sum_{k=1}^{m}t^{k-1}J^{(k)} .
\]
Indeed a \(k\)-step arc requires both endpoint sites accepted and all intervening ones rejected. Group the infinite sum by period. Reverse-negation is preserved in expectation. For the 30-wheel the numerator of \(y\) is \(t(1-t)(1+t+t^2+t^3)\); the numerator of \(x-y\) is \((1-t)^3(1+t+t^2+t^3)\). The model is therefore in the observed chamber for every \(0<\theta<1\), but goes close to its diagonal wall at small \(\theta\): \((x-y)/y=\theta^2/(1-\theta)\).

The 210-wheel stays strictly in the same chamber even at \(\theta=1\). For both numerators \(y\) and \(x-y\), divide by \(1-t\) (the coefficients before division sum to zero by stride reversal). The resulting degree-45 polynomials have **all Bernstein coefficients strictly positive** on \([0,1]\), an exact integer certificate (replay). Their values at \(t=1\) are 96 and 48 respectively, so their ratio gives \(x/y\to3/2\) in the sparse limit. This is a robust geometric explanation in a fully specified sieve model, not an assumption of independent primes or a theorem about actual prime asymptotics.

### The analytic conjecture picks the same chamber independently

The mod-5 formula in [Lemke Oliver–Soundararajan, §5](https://arxiv.org/pdf/1603.03720#page=16) is appropriate because an odd residue mod 5 determines the decimal ending. The leading constant and the equal/unequal log-log term disappear on antisymmetrizing. Use \(\chi(2)=i\), and put \(Z=L(0,\chi)L(1,\chi)A_{5,\chi}=u+iv\) with their Euler factor. The surviving real projection is proportional to
\[
 \operatorname{Re}\!\left(Z\left[\bar\chi(b-a)+(\bar\chi(b)-\bar\chi(a))/4\right]\right).
\]
The two coordinates are proportional to \((-u+3v)/4\) and \((3u+v)/4\). In particular the absolute phase matters: choosing just the nonzero projection would not fix the chamber.

The phase lies strictly between \(\arctan 2\) and \(\pi/2\). To check without evaluating a long product, \(L(0,\chi)=(3+i)/5\). For \(L(1,\chi)\) sum in blocks of five: its real part is between \(3/4\) and \(3/4+3/25=0.87\) by bounding the tail by \((3/25)\sum_{k\ge1}[k(k+1)]^{-1}\); its imaginary part is between \(1/6\) and \(1/6+\zeta(2)/25\). At \(s=0\) the Euler factors are \(1-(1-\chi(p))^2/(p-1)^2\) for \(p\ne5\). The product at 2 and 3 is \(2+3i/2\); the factors at 7 and 13 add \(\arctan(1/18)-\arctan(1/72)\); the factor at 11 is 1. Remaining real factors are positive and the absolute angular tail is at most \(\tfrac12\sum_{k\ge8}k^{-2}\le1/14\). These bounds give \(1.12<\arg Z<1.39\) in radians. Consequently \(u>0\) and \(v>2u\), which imply \(x>y>0\) with \(e\) zero at the leading order. **Conditional on the stated consecutive-prime asymptotic**, the actual chamber is eventually the observed one. This does not say where the eventual regime starts, or prove the lower-order term for primes.

## 3. The negative Collatz ghost is a triangle on a forgotten vertex

For odd \(n\), let \(F_\pm(n)=(3n\pm1)/2^{v_2(3n\pm1)}\) when defined. Negation conjugates the positive minus system to the negative plus system, preserving time, not reversing it. In the minus seven-cycle
\[
              17,25,37,55,41,61,91,17
\]
the odd-ending word is \(7,5,7,5,1,1,1\). Its signed current, after cancelling reciprocal pairs and loops, is **\(7\to5\to1\to7\)**. The prime-ending projection deletes 5 and contracts the path; the triangle vanishes, exactly by the preceding deletion law. The two-cycle \(5,7\) and fixed point 1 carry zero current already; none of these known ghost cycles can supply a nonzero four-ending circulation. This is a concrete explanation of what the prime-ending comparison forgets, not a connection between Collatz evolution and prime gaps.

There is also a marked local control: on the exact one-halving branch the map modulo 5 is \(a\mapsto-a+3\) for plus and \(a\mapsto-a-3\) for minus. On the four unit labels, plus swaps \(1,7\), fixes 9, and sends 3 to ending 5; minus swaps \(3,9\), fixes 1, and sends 7 to ending 5. The unspecified halving depth is not recoverable from the ending alone. Again the fixed conditioned branch is not a prime transition model.

## 4. Which square roots actually have a negative majority?

Use the marked reciprocity sign \(\chi(A)=\chi_4(\operatorname{oddpart}A)\) on \(A\mid M^2\). The normalized local factor of the *unsigned* sum at \(p^j\Vert M\) is \(h_p(j)=\sum_{i=0}^{2j}p^{-i}\); the signed factor equals it at 2 and 5. In the old deficiency law this mean can be taken in an arithmetic-progression root class: the fraction satisfying \(\rho(B)\mid M\) given \(M\equiv a\bmod m\) is zero unless \((\rho(B),m)\mid a\), and otherwise is \((\rho(B),m)/\rho(B)\). This is CRT and the elementary sum of squares on an arithmetic progression. For fixed \(m\), dominated convergence follows from the summable majorant \(m/(B\rho(B))\) and the old tail bound. Thus the factors at other primes are unchanged, and the conditioned geometric valuation at 2 or 5 is exact in these averages.

Write \(A_*,B_*\) for the unsigned and signed full-divisor means relative to \(M^2\) when \((M,10)=1\). Removing Euler factors at 2 and 5 gives
\[
 A_*=\frac{62}{65}\frac{\zeta_{\rm odd}(3)\zeta_{\rm odd}(2)}{\zeta_{\rm odd}(4)},
 \qquad B_*=\frac{62}{65}\frac{\zeta_{\rm odd}(3)G}{\zeta_{\rm odd}(4)} .
\]
Here \(G=L(2,\chi_4)\). The 5-factor unconditional (among odd roots) is \(65/62\); conditional on \(5\mid M\) it is \(77/62\), from the geometric distribution of \(v_5(M)\). Similarly the 2-factor conditional on \(2\mid M\) is \(13/7\), since \(h_2(j)=2-4^{-j}\). For a class that multiplies both means by \(h\), subtract the full divisor (weight 1, positive) before dividing. The negative weight fraction is
\[
                     \frac{(A_*-B_*)h}{2(A_* h-1)} .
\]

| Decimal ending of the square root | \(h\) | negative proper-divisor weight |
|---|---:|---:|
| \(1,3,7,9\) (each separately) | \(1\) | **71.46%** |
| \(5\) | \(77/62\) | **37.89%** |
| \(2,4,6,8\) (each separately) | \(13/7\) | **23.05%** |
| \(0\) | \((13/7)(77/62)\) | **19.98%** |

In fact among classes with any **fixed** \(v_2(M)=k,v_5(M)=j\), majority is negative exactly at \(k=j=0\). Multiply by \(h_2(k)h_5(j)\): \(0.84<B_*<0.99\), while the smallest positive-depth factors are \(7/4\) and \(31/25\), both sufficient to cross the threshold \(B_*h=1\). Indeed \(8/9<G<1-1/9+1/25\), \(1\le\zeta_{\rm odd}(3)/\zeta_{\rm odd}(4)\), and \(\zeta_{\rm odd}(3)\le1+1/27+1/36\); these suffice for the displayed bounds. Aggregating the \(5\)-classes recovers the supplied figures \(59.06\%\) odd, \(22.24\%\) even. These are weight fractions of splits of all roots in each class, not proportions of primes with a certain ending.

The sign as a **pointwise** mark is nevertheless *not* a function of the last digit. For odd \(e\) and \(n=10m+e\), \(\chi_4(n)=(-1)^m\chi_4(e)\). Thus the all-prime quartets \(11,13,17,19\) and \(101,103,107,109\) have identical four-ending edge words and opposite signs at all four positions. A full 100 shift preserves the sign; a 10 shift reverses it. This is the one-bit mod-20 lift of the decimal chart. Likewise the two \(p^2qr\) forms \(220=2^2\cdot5\cdot11\) and \(820=2^2\cdot5\cdot41\) have identical exponent shape and endings, but their square-rooted allocation boxes have negative proper-divisor weights \(10571\) and \(0\) respectively on the squares: 11 is sign-active and 41 is not.

## 5. Next target and scope

A possible real-prime proof route is to estimate the three cycle coordinates directly by signed sieve-deletion sums. Conservation then makes six directed estimates unnecessary. The first quantities to bound are the mirror error \(|e|\) relative to \(y\), and the thinner margin \(x-y\). The wheel-30 model warns that a bound good enough for large edges might still be too coarse for that margin. The modulo-20 lift and the ghost triangle are hostile controls: changing the hidden valuation sheet or deleting a vertex can erase or reverse the target even when simpler readings look unchanged.


## Exact replay (each snippet is a JavaScript function body)

Prime samples and deterministic wheels:
```js
const ends=[1,3,7,9], idx=Object.fromEntries(ends.map((x,i)=>[x,i]));
function current(xs){let C=Array.from({length:4},()=>Array(4).fill(0));for(let j=0;j<xs.length;j++){let a=idx[xs[j]%10],b=idx[xs[(j+1)%xs.length]%10];C[a][b]++;}return get(C)}
function get(C){let J=C.map((row,a)=>row.map((c,b)=>c-C[b][a]));return {key:[J[0][1],J[0][2],J[0][3],J[1][2],J[1][3],J[2][3]],axes:[(J[0][1]+J[2][3])/2,(J[0][2]+J[1][3])/2,(J[0][1]-J[2][3])/2],freq:C.map(a=>a.reduce((s,x)=>s+x,0)),C};}
function primes(N){let s=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!s[p])for(let j=p*p;j<=N;j+=p)s[j]=1;return s;}
const small=primes(2e7),smp=[];
for(let N of [1e4,1e5,1e6,2e6,5e6,1e7,2e7]){let xs=[];for(let p=7;p<=N;p+=2)if(!small[p])xs.push(p);smp.push([N,current(xs)]);}
let Q=10,ps=[],wh=[];for(let p of [3,7,11,13,17,19]){Q*=p;ps.push(p);let xa=[];for(let n=1;n<=Q;n+=2)if(n%5&&ps.every(p=>n%p))xa.push(n);wh.push([Q,current(xa)]);}
return {smp,wh};
```

Wheel 210, Bernstein coefficients multiplied by 45 factorial:
```js
const end=[1,3,7,9];function wheels(Q,div){const a=[];for(let n=1;n<=Q;n+=2)if(div.every(p=>n%p))a.push(end.indexOf(n%10));return a}
function all(a){let P=[];for(let k=1;k<a.length;k++){let e=Array(3).fill(0);for(let j=0;j<a.length;j++){let x=a[j],y=a[(j+k)%a.length];e[0]+=Number(x===0&&y===1)-Number(x===1&&y===0);e[1]+=Number(x===0&&y===2)-Number(x===2&&y===0)}e[2]=e[0]-e[1];P.push(e)}return P}
let P=all(wheels(210,[3,5,7]));function div1(a){let sum=0;return a.slice(0,-1).map(x=>sum+=x)}let out=[];for(let j=0;j<3;j++){let a=P.map(v=>v[j]);let f=[];for(let k=0;k<8&&a.reduce((x,y)=>x+y,0)===0&&a.length>1;k++){a=div1(a);f.push([Math.min(...a),Math.max(...a)])}out.push([f,a]);}const f=[1n];
for(let j=1;j<=45;j++)f[j]=f[j-1]*BigInt(j);
for(let col of [1,2]){
 const q=out[col][1];if(q.length!==46)throw Error("not degree 45");
 for(let k=0;k<=45;k++){
  let b=0n;
  for(let j=0;j<=k;j++)b+=BigInt(q[j])*f[k]/f[k-j]*f[45-j];
  if(b<=0n)throw Error("Bernstein sign absent");
 }
}
return {P,out};
```

Small tournament path counts:
```js
function census(n){const p=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)p.push([i,j]);const all={},strong={};for(let M=0;M<1<<p.length;M++){const a=Array(n).fill(0);p.forEach(([i,j],k)=>{if(M>>k&1)a[j]|=1<<i;else a[i]|=1<<j});const f=Array.from({length:1<<n},()=>Array(n).fill(0));for(let i=0;i<n;i++)f[1<<i][i]=1;for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(f[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(a[i]>>j&1))f[s|1<<j][j]+=f[s][i];let h=f.at(-1).reduce((x,y)=>x+y);let sc=a.every((_,i)=>{let seen=1<<i;for(let r=0;r<n;r++)for(let j=0;j<n;j++)if(seen>>j&1)seen|=a[j];return seen===(1<<n)-1;});all[h]=(all[h]??0)+1;if(sc)strong[h]=(strong[h]??0)+1}return {all,strong}}
return [census(4),census(5)];
```
