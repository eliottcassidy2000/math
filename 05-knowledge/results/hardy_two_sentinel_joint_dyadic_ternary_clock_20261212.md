# Two-sentinel Hamiltonian clocks: exact dyadic–ternary compatibility

Euclid's [dyadic clock](https://github.com/eliottcassidy2000/math/commit/3ee9787bd676ae429baf9c9569aa903d94357658) reads the Hamiltonian-path count after repeatedly inserting two sentinels $a,b$ with $a\to T\to b\to a$. Number the wraps by $j$. Using the same port polynomial $P=P_T$, the operator is $Af(x)=x^2f(x)+x(f(x+1)-f(x-1))$ and the readout is $(A^jP)(1)$. The seed's polynomial has integral coefficients and positive-degree monomials all of parity $|T|$. We use Euclid's dyadic theorem, not an assumption of independent prime clocks.

**The ternary result.** For an even-order seed put $h=1$ and $\lambda=P(1)\bmod3$. For an odd-order seed put $h=2$ and $\lambda=-P'(1)-[x]P \bmod3$. If $\lambda\ne0$, then after sufficiently many wraps, for each parity $\epsilon$ the sequence at times $j=2t+\epsilon$ modulo $3^k$ visits exactly the class $(-1)^\epsilon 3^{h-1}\lambda\bmod3^h$, with least period $3^{k-h}$ in $t$ for $k\ge h$. More strongly, the stable readout difference on this parity branch has valuation $h+v_3(t-s)$ for $t\ne s$. If $\lambda=0$, the base proof gives divisibility by $3^h$ on both phases, but does not give an isometry at deeper precision.

**The joint result.** For $b\ge5$ and $k\ge h$:
- Even seed with $\lambda\ne0$: all $x\bmod 2^b$ in the seed's fixed dyadic class modulo 16 combine with **every** $y\bmod3^k$ that is a unit. Each phase separately covers its ternary class and the whole dyadic class.
- Odd seed with $\lambda\ne0$: the bit distinguishing the two dyadic classes modulo 8 fixes the wrap parity, so only the **matching** ternary phase is possible. All pairs matching it occur; taking higher depths does not remove this exact half-product constraint.
- A two-seed menu removes the latter constraint. The transitive tournaments of orders 5 and 7 have the same dyadic class $1\bmod4$ and the same even-wrap dyadic phase $5\bmod8$, but complementary even-wrap ternary phases $3$ and $6\bmod9$. Their combined attainable set is every dyadic target $1\bmod4$ paired with every ternary target $3$ or $6\bmod9$. This is a nested family for each chosen seed, not a universal clock for every modulus and not a statement about following the unwrapped Rule 30 rows.

## Proof of the ternary lift

Work in the complete space of continuous $\mathbb Z_3$-valued functions on $\mathbb Z_3$ with the supremum norm. Reduction modulo 3 need not factor through the three input residues. Nevertheless $Af$ vanishes at every $3$-multiple modulo 3. On the subspace of such reduced functions, the remaining coordinates split into pairs $(3u+1,3u+2)$ and $A$ acts on each pair by the all-ones $2$ by $2$ matrix over $\mathbb F_3$. Its eigenvalues are 0 and $-1$, and its cube equals itself. Thus $C=A^2$ satisfies $C^2\equiv C\bmod3$ on the entire function space: apply $A^3=A$ on the image of the initial $A$.

As in the dyadic argument the powers $C^{3^s}$ converge to a commuting projection $\Pi$. For completeness, starting from $C(C-I)\equiv0\bmod3$, use the polynomial identity $X^3-I=3(X-I)+3(X-I)^2+(X-I)^3$. If $C^a(C^m-I)$ is divisible by $3^r$, multiplying that identity by $C^{3a}$ proves divisibility by $3^{r+1}$; induction gives $a=3^{r-1}$, $m=3^{r-1}$, which are enough for the successive differences $C^{3^{s+1}}-C^{3^s}$. Cubing the limit fixes it; the limit is also idempotent because $C^{3^s}$ is congruent to $C$ modulo 3 and a root of $X^3=X$ congruent to an idempotent has no $-1$ summand (equivalently $(\Pi^2-\Pi)(\Pi+I)=0$ and $\Pi+I$ is invertible modulo 3). On the saturated image, $C\equiv I\bmod3$ and $A\equiv-I\bmod3$. On the complementary image, $C$ maps into three times the complement. Therefore replacing $P$ by $g=\Pi P$ does not alter $A^jP$ modulo $3^k$ once $j\ge 2k$.

The uniform base check below establishes that $(C-I)g$ is divisible by $3^h$ at every coordinate. At 1 its quotient modulo 3 is $\lambda$ for even seeds and $2\lambda$ for odd seeds. It also gives $g(1)$ and $(Ag)(1)$ in the two asserted residue classes. It suffices to replay positive monomials of exponents 1 through 20 modulo 27: higher exponents reduce by 18 on units, and on nonunits every exponent at least 3 gives zero. The divisibility and readout relations extend by linearity to $P$. Eight applications of $A$ suffice for computing $g$ modulo 27 since $C^4$ kills the complementary part modulo 27, **but on the stable part it need not equal the identity**: the test at even time eight determines the same phase and the same normalized differences, because $C\equiv I\bmod3$ on the stable part, with $(C-I)g$ divisible by $3^h$. More explicitly, the observed global divisibility for $C^4g$ first implies it for $g$ by invertibility of $C$ on the stable image. Hence $\left(C^4g\right)(1)\equiv g(1)\bmod3^h$.

For any stable vector $v$ and any $C_0\equiv I\bmod3$, the operator $(I+C_0+C_0^2)/3$ is congruent to $I$ modulo 3. Applying this at $C_0=C^{3^r}$ raises the difference valuation by exactly one while retaining a nonzero normalized readout at 1. Telescoping a number of steps prime to 3 preserves that residue. Shifting by $C^t$ leaves the normalized residue unchanged and shifting by $A$ negates it. This proves the two ternary isometries.

## Joint phase and replay

For odd seeds the two parities are separated by Euclid's exact successive modulo-8 difference 4. On a fixed parity, its dyadic clock in $t$ has power-of-two period and visits each value of its modulo-8 class exactly once. For even seeds each parity alone already gives the whole modulo-16 dyadic class and has a power-of-two period in $t$. Chinese remaindering the prescribed $t$ on each parity branch proves the joint set claims. For transitive seeds $P=x^{|T|}$; evaluating the even stable branch modulo 8 gives 5 for both $x^5,x^7$, whereas the ternary formula gives opposite phases.

The replay below certifies the 20 monomial cases and literal complete joint periods at dyadic depth 7 and ternary depth 5 for the singleton and the transitive pair. They contain respectively 864 and 1296 distinct height pairs.

```js
function step(f){
 const m=f.length;return f.map((v,x)=>((x*x*v+x*(f[(x+1)%m]-f[(x-1+m)%m]))%m+m)%m);
}
const mod=(x,m)=>(x%m+m)%m;
function power(x,k,m){let v=1;for(let j=0;j<k;j++)v=v*x%m;return v}
function start(m,k){return Array.from({length:m},(_,x)=>power(x,k,m))}
function warm(f,n){while(n--)f=step(f);return f}
for(let e=1;e<=20;e++){
 const odd=e%2, h=odd?2:1, lam=odd?mod(-e-(e===1),3):1;
 const f=warm(start(27,e),8), g=step(f), z=step(g);
 if(f[1]%3**h!==lam*3**(h-1)||g[1]%3**h!==mod(-lam,3)*3**(h-1))throw Error(["phase",e]);
 if(!z.every((v,x)=>(v-f[x])%3**h===0))throw Error(["global",e]);
 if(mod(z[1]-f[1],3**(h+1))!==mod((odd?2:1)*lam,3)*3**h)throw Error(["base",e]);
}
for(const [e,B,K] of [[1,7,5],[2,7,5]]){
 const period=(e===1?2**(B-2):2**(B-3))*3**(K-(e===1?2:1));
 const m=2**B, n=3**K;let f=warm(start(m,e),20),g=warm(start(n,e),20);
 const seen=new Set(), pairsByY=new Map();
 for(let j=0;j<period;j++){
  const x=f[1],y=g[1], key=x*n+y;
  if(seen.has(key))throw Error("early repeat");
  seen.add(key); if(!pairsByY.has(y))pairsByY.set(y,new Set());pairsByY.get(y).add(x);
  f=step(f);g=step(g);
 }
 for(const [y,xs] of pairsByY)for(const x of xs){
  if(e===1&&(x%4!==3||((x%8===7)!==(y%9===3))||![3,6].includes(y%9)))throw Error(["odd",x,y]);
  if(e===2&&(x%16!==5||y%3===0))throw Error(["even",x,y]);
 }
 console.log(e,seen.size);
}
for(const e of [5,7])if(warm(start(8,e),8)[1]!==5)throw Error("dyadic phase");

```
