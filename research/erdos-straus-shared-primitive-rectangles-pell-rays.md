# Shared Erdős–Straus primitive rectangles are Pell rays

**PROVED (local classification).** Fix a prime (p\equiv1\pmod4). In the [primitive rectangle graph](https://github.com/eliottcassidy2000/abstract-structures/blob/11a1138b02ef654051362c3fdcdc8d336071a021/number-theory/erdos-straus-primitive-rectangle-slope-escape.md), an edge with coprime positive sides (u,v) can carry both a Type I and a Type II mark at the same (p) only when **both marks equal (u+v)**. The full geometric list of doubly markable edges comes from one-parameter integer rays. This is a statement about sharing the primitive pair, not sharing the first denominator. For the underlying Type I and II parameter spaces see [Elsholtz–Tao, §2](https://terrytao.wordpress.com/wp-content/uploads/2011/07/egyptian-count13.pdf).

## Simultaneous-mark rigidity

Put $s=u+v$. The marks $m,n\mid s$ obey $mp\equiv-1$ and $p\equiv-n\pmod{4uv}$, so $mn\equiv1\pmod{4uv}$. Both are $3\pmod4$. Write
```
mn = 1 + 4juv,    j >= 1,
Q = s²/(mn) = (s/m)(s/n),
C = 4jQ - 2 >= 2.
```
Then $u^2-Cuv+v^2=Q$. There is a strong descent for this particular norm: for $0<u\le v$, the other root in the second coordinate is $w=Cu-v$. Since $f(u)=(2-C)u^2-Q<0$, where $f(z)=z^2-Cuz+u^2-Q$, we have $w<u<v$. If $w=-h<0$, the norm equation would give $Q=u^2+Cuh+h^2\ge C+2=4jQ$, impossible. Hence $0\le w<u$. Replace $(u,v)$ by $(w,u)$, preserving the norm and gcd. Eventually one coordinate is zero; the other is the gcd, so $Q=1$ for primitive sides. In fact, for any positive integer pair with these identities $Q=\gcd(u,v)^2$. Now $s/m=s/n=1$.

## All rays, the exact aspect gap, and witnesses

For $j\ge1$, let $C=4j-2$. Start at $(0,1)$ and iterate $(u,v)\mapsto(v,Cv-u)$. Reversing the preceding descent shows that this generates all positive primitive norm-one pairs for this $C$, up to swapping sides. The sum alternates between $1$ and $3\bmod4$ along the ray because $C\equiv2\pmod4$. Retain only pairs with sum $3\bmod4$. Every such pair supports both markings for exactly the single reduced residue $p\equiv-(u+v)\pmod{4uv}$: its sum squares to one modulo (4uv), so the two rules agree. Each such progression contains infinitely many primes by Dirichlet.

* At $j=1$ the ray is consecutive pairs. In particular $(1,2)$ covers exactly $p\equiv5\pmod8$ in this lane.
* At $j=2$ the ray starts $(0,1),(1,6),(6,35),(35,204),\ldots$. The pair $(1,6)$ works at $p=17$, giving Type I denominators $(510,5,30)$ and Type II $(6,17,102)$.
* Any nonconsecutive shared edge has (v/u>3+2\sqrt2) when (u\le v). Indeed (v/u+(u/v)=C+1/(uv)>C\ge6). The retained (j=2) pairs approach (3+2\sqrt2), so the threshold is sharp. For fixed (j\ge2), the number through height (H) is \(\frac{\log H}{2\log((C+\sqrt{C^2-4})/2)}+O_j(1)\).

Thus the intersection of the two marked graphs is contained in these explicit sparse rays (one linear ray, the rest geometric). This does not show that every prime admits a shared rectangle, a shared first denominator, or even one representation. The intersection is strictly more selective than the [quadratic-character cut](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/research/erdos-straus-rectangle-quadratic-cut-height.md). Different edges can carry the two types and evade the rigidity.

## Coverage collapses to the one-side family

**Exact corollary.** Every shared rectangle's progression is contained in the progression of the shared rectangle `$1,s−1$`, with the same sum `s`. Thus for `p ≡ 1 mod 4` **a shared primitive rectangle exists if and only if `$p+1$/2` has a prime factor `3 mod 4`**.

To prove the containment, take `t=(s−1)/2` odd. From the norm equation, `t$t+1$=j uv`. If an odd prime `q` divides `j`, then `C ≡ −2 mod q`. The ray coordinates `x_0=0,x_1=1,x_$i+2$=C x_$i+1$−x_i` satisfy `x_i ≡ (−1)^(i−1)i mod q` for positive i. The retained index i is odd, so `s=x_i+x_$i+1$ ≡ −1 mod q`; in particular `q` cannot divide t. Hence `gcd$t,j$=1` and `t | uv`. Also `uv` is even, so `2t | uv`. The modulus `4(s−1)` therefore divides the original modulus `4uv`. The smaller rectangle has sum s and s squares to one mod `4(s−1)` since `s+1 ≡ 0 mod 4`. This gives both marks in the projected progression.

Writing `s−1=2t`, its progression is `(p+1)/2=t(4k−1)` for a positive integer k. The right factor contains a prime `3 mod 4`. Conversely choose such a prime q dividing `(p+1)/2`: take `t=(p+1)/(2q)` and `k=(q+1)/4`. The resulting `(1,2t)` works. For example **73 cannot carry both types on any shared edge** because `(73+1)/2=37`, even though `4/73=1/20+1/219+1/4380`. The shared-edge construction nevertheless has relative density one among primes `1 mod 4`: for a fixed finite bank of primes `q ≡ 3 mod 4`, CRT and the prime number theorem in fixed progressions give a miss proportion `∏_q(1−1/(q−1))`, which tends to zero as the bank grows. This deduction uses no variable-modulus error bound. An independent finite scan through 200,000 found 8,977 primes in this lane and 7,755 shared-edge hits; allowing all rays rather than only `u=1` added none.

## Structural transfer and next test

The natural lattice move is the unimodular matrix with rows ((0,1),(-1,C)). It preserves one indefinite quadratic form and gives one positive successor at fixed trace, unlike the three independent branches of the primitive Pythagorean triple tree. On the graph side, an edge in the intersection is not merely a pair of independently found local marks: multiplication and descent force them to be identical. This is a stronger registration constraint than projecting both colors onto the same character cut. A useful next question is to quantify the exception set and explain what allowing two different edges at one first denominator recovers.

## Quantitative upper bound for exceptions

The number of primes `p≤X, p≡1 mod 4` that admit no shared edge is **`O(X/(log X)^(3/2))`**. This is an upper bound only, not a lower bound or a statement of the true order.

Sift the integers `n≤X, n≡1 mod 4`. For each odd prime `ell≤z=X^(1/10)` forbid `n≡0 mod ell` and, if `ell≡3 mod 4`, also forbid `n≡−1 mod ell`. A missed prime above z survives by the exact test. The forbidden count is `nu(ell)=1+1_(ell≡3 mod 4)`. For squarefree d supported on those primes, the count in all forbidden classes at d is `(X/4)alpha(d)+O(nu(d))`, with multiplicative `alpha(ell)=nu(ell)/ell` and `nu(d)`, by CRT.

For clarity the upper-bound sieve here only needs the following elementary optimization. Put `g(ell)=alpha(ell)/(1−alpha(ell))`, multiplicative, and `G=sum_(d≤z) g(d)` over the supported squarefree d. Majorize the surviving indicator by the square of the sum of the sieve weights over the forbidden divisors of n, with `lambda_1=1`. The main quadratic form is `sum lambda_d lambda_e alpha(lcm(d,e)) = sum_r y_r²/g(r)`, where `y_r=sum_(r|d) lambda_d alpha(d)`. This follows from expanding `1/alpha(gcd(d,e))=sum_(r|gcd(d,e)) 1/g(r)`. Use `y_r=mu(r)g(r)/G`; Möbius inversion gives `lambda_1=1` and main term `1/G`. Also `|lambda_d| ≤ 1`: its value in absolute magnitude is `g(d)/(G alpha(d))` times the sum of `g(k)` over `k≤z/d, gcd(k,d)=1`. The sum defining G contains every such k times every divisor of d, so the inequality follows from `prod_(ell|d)(1+g(ell))=g(d)/alpha(d)`. The total error is at most `O(z^4)` by bounding `nu(lcm(d,e))≤z²` termwise.

To see `G ≫ (log z)^(3/2)`, choose `y=z^(1/10)`. Normalize the Euler product `prod_(3≤ell≤y)(1+g(ell))` to a probability measure on squarefree d. Each ell is included independently with probability `alpha(ell)`, so the expected log d is at most `2 sum_(ell≤y) log(ell)/ell = (2+o(1))log y`. Markov leaves a fixed positive fraction of the product at d≤z. The product is `≍(log y)^(3/2)` by Mertens for primes and for the class 3 mod 4, as the quadratic terms in the logarithm are summable. The main term dominates `O(z^4+z)`. This rate concerns the intersection carrier only, not Erdős–Straus exceptions overall.

## FINITE-EXACT replay

At height 512 the two enumerations agree: 79,852 primitive pairs, 292,238 ordered label tests and 384 shared edges (before selecting the prime).

```js
const H=512;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const brute=new Set(), generate=new Set();
const divs=Array.from({length:2*H+1},()=>[]);
for(let m=3;m<=2*H;m+=4)for(let s=m;s<=2*H;s+=m)divs[s].push(m);
let pairs=0, tests=0;
for(let v=1;v<=H;v++)for(let u=1;u<=v;u++)if(gcd(u,v)===1){
 ++pairs;
 for(const m of divs[u+v])for(const n of divs[u+v]){
  ++tests;
  if((m*n-1)%(4*u*v)===0){
   if(m!==u+v || n!==m)throw Error([u,v,m,n]);
   brute.add(u+','+v);
  }
 }
}
for(let c=2;c<=H;c+=4)for(let [u,v]=[0,1];v<=H;[u,v]=[v,c*v-u])if(u>0&&(u+v)%4===3)generate.add(u+','+v);
if(brute.size!==generate.size||[...brute].some(x=>!generate.has(x)))throw Error("mismatch");
console.log(pairs, tests, brute.size);

```
