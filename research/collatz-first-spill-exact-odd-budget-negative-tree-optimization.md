# Exact first-spill odd budgets from a shortest negative preimage

This gives the missing construction after the [2.2904887…k−O(log k) bound](https://github.com/eliottcassidy2000/math/blob/2922c47cfb789f78d26d34908c186c11ad448208/research/collatz-first-spill-two-point-two-nine-odd-step-lower-bound.md). It is sharp over infinitely many members of each named spill family, not a claim to find a rival for every member. Use shortcut steps and count odd inputs, with the first fresh incoming step included.

Let x=8^k m−5, m≡1 mod 8, k≥10. Its first spill is y=(9^k m−5)/2; the fresh incoming arm first goes backward to the odd parent Q=3^(2k−1)m−2. Set h=2k−1. Let L(h) be the least number of shortcut steps in a reverse path in the negative shadow from −2 that has h odd inversions. Ignore inversions after the h-th odd one. Equivalently, start at N=2 in magnitudes and make h operations

    N ↦ (2^a N+1)/3,   a≥1 with integral output.

Minimize the total a. Such paths always exist: from a ternary unit pick the first legal exponent or add two to it so that the next magnitude is not 0 mod 3. The two candidate next residues differ by one mod 3. Put A=2^L(h) and define d_* to be the least nonnegative d such that

    (2/3)^d A < 8^k.

**Exact optimal eventual budget: 2k+d_*.** The [addendum below](#addendum-the-all-seed-bound-and-every-attaining-residue-class) proves the uniform all-seed bound and classifies all attaining residues. Below that budget no fresh smaller source exists for sufficiently large m in the family. At that budget an explicit infinite arithmetic progression of m realizes a fresh smaller source, by using only valuation-one odd inverses after the reference prefix. In particular the lower shadow bound is not itself the asymptotic answer: the missing exponent is precisely a shortest negative preimage problem in one dimension.

## Lower bound uniform over words and even delays

Every legal positive arm from Q shares h odd inversions with the integral shadow at −2. At that checkpoint its positive height is 2^L m−N, for a shadow path with h inversions ending at −N and total length L≥L(h). The distinct negative odd heights give

    2^L/3^h ≥ (N/2) P(h),   P(h)=∏_(i=1)^h (1−1/[3(2i+1)]).

This is the marked telescoping product from the earlier shadow argument. In particular the checkpoint plus one is at least A(m−c)+1, where c=2/[3^h P(h)]; here c<1 so replacing 2^L by A preserves the inequality for every m≥1. The post-shadow positive inverse multiplication in z+1 is exactly 2/3 at an odd step and strictly increases at an even step. After d further odd inversions the source plus one is therefore at least (2/3)^d[A(m−c)+1]. For d<d_* its slope in m exceeds 8^k. Equality of slopes cannot occur if d≥1, because powers of 2 and 3 are disjoint; at d=0, A>8^k follows from the earlier exact shadow inequality (2/3)(9/8)^kP(h)>1 and N≥4 for h≥19. Also the earlier bound excludes a smaller source stopping before the checkpoint. This proves eventual exclusion uniformly over all words: if d_0=d_*−1, the single sufficient condition m≥ c (2/3)^d_0 A / [(2/3)^d_0 A−8^k] pays for every d≤d_0 at once.

## Match the bound with one more ternary address

Take a shortest shadow path, with final magnitude N. Its positive lift is legal from Q for every positive m in this family. Now prescribe

    A m ≡ N−1 mod 3^d_*.

The odd positive checkpoint z then has z+1 divisible by 3^d_*, so d_* successive valuation-one inverse steps are legal. They give the exact source

    z_source+1 = (2/3)^d_* (A m−N+1).

CRT joins the prescribed ternary class to m≡1 mod 8. Its slope in m is strictly below 8^k, so every sufficiently large lift gives 0<z_source<x. The final incoming edge to y is the odd step from Q, not the anchor's even edge. No claim about other meeting sites is needed.

## What determines the large-k coefficient?

Let N_min(h) be the smallest magnitude reached in the negative tree at exactly the h-th odd inversion, when even delays before it are arbitrary. The same product gives

    (N_min(h)/2) P(h) ≤ 2^L(h)/3^h ≤ N_min(h)/2.

For the upper bound, simply use a word reaching N_min. Thus the optimal eventual spill budget is

    [2+log(9/8)/log(3/2)] k + log N_min(2k−1)/log(3/2) + O(log k).

The previous linear constant is attained to o(k) iff these marked shortest-height negative preimages grow subexponentially along odd depths. That is now an explicit negative-rail problem, not an assumption about typical Collatz trajectories.

## Exact budgets on ten rungs

For k=10,…,19 the minimum odd budgets are **34,38,42,44,47,49,51,55,59,61**. In these ten cases the stronger exact cutoff test below makes the lower bound valid for *every* m≡1 mod 8, not only sufficiently large ones; each minimum is attained on a progression. At k=10, m=37,885,225 gives the original seed 40,678,950,594,150,395 and fresh smaller seed 35,672,379,476,606,975 meeting at 66,048,805,779,187,610. This optimizes odd steps; arbitrarily many halvings were allowed in the lower bound.

```js
function opt(h){
 for(let L=h;;L++){
  function visit(N,i,rest){
   if(i===h)return [N,[]];
   if(N%3n===0n)return;
   const first=N%3n===1n?1:2;
   for(let a=first;a<=rest-(h-i-1);a+=2){
    const hit=visit(((N<<BigInt(a))+1n)/3n,i+1,rest-a);
    if(hit)return [hit[0],[a,...hit[1]]];
   }
  }
  const hit=visit(2n,0,L);if(hit)return [L,...hit];
 }
}
let depths=[];
for(let k=10;k<=19;k++){
 const h=2*k-1,K=BigInt(k),[L,N,w]=opt(h),A=2n**BigInt(L);
 let d=0;while(A*2n**BigInt(d)>=8n**K*3n**BigInt(d))d++;
 depths.push(2*k+d);
 let p=3n**BigInt(h),q=1n;
 for(let j=1n;j<=BigInt(h);j++){p*=6n*j+2n;q*=6n*j+3n;}
 const j=BigInt(d-1);
 if(A*2n**j*(p-2n*q)<8n**K*3n**j*p)throw Error("all-m floor");
 if(k!==10)continue;
 const m=37885225n,Y=(9n**K*m-5n)/2n,X=8n**K*m-5n;
 let z=(2n*Y-1n)/3n;
 for(const a of [...w,...Array(d).fill(1)]){
  let b=(2n**BigInt(a))*z-1n;if(b%3n)throw Error("lift");z=b/3n;
 }
 if(z!==35672379476606975n||z>=X||Y!==66048805779187610n)throw Error("rival");
}
if(depths.join()!=="34,38,42,44,47,49,51,55,59,61")throw Error("budget");
```

Archive draws: the [998001 carry operator](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/decimal_998001_composable_carry_operator_and_proof_forge_20261209.md) motivates keeping the terminal residue needed for the next tranche of inverse steps; [Erdős 600's perfect-matching budget](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/research/gauss_erdos600_catalan_shared_rounding_perfect_matching_budget_20261213.md) suggests pairing a global lower budget with a single attaining witness; the [primitive-divisor guard graph](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/gilbreath_zeckendorf_wrap_single_integer_primitive_divisor_erdos_20261212.md) distinguishes per-layer routing from a new global coordinate.

## Addendum: the all-seed bound and every attaining residue class

**The budget $2k+d_*$ is a lower bound for every allowed positive seed at every $k\ge10$.** Moreover, at that budget the entire attaining set is
```
m = 1 mod 8,   A m = N−1 mod 3^d_*,
```
where $N$ ranges over endpoints of shortest length-$L(h)$ negative shadow words with $h=2k-1$ odd inversions. Every positive lift in this union works. A seed outside the union has no smaller fresh rival at the budget, though it may have one with more odd steps. These statements concern this named spill only, not descent or a meeting elsewhere.

### Uniform separation of the two slopes

Write $r=2/3$, $c=2/(3^h P(h))$, and $\Gamma_d=2^{L(h)+d-3k}/3^d-1$. Each factor of $P(h)$ is at least $i/(i+1)$, so $c\le4k/3^{2k-1}<1/4$. The shadow construction gives $L(h)\le4h<8k$; $d_*\le9k$ because $(3/2)^9>2^5$. Also $d_*>0$ by the original exact shadow inequality. The needed quantitative separation is
```
|Γ_d| > max(8k / 3^(2k−1), 4 / 8^k)     (0 ≤ d ≤ d_*).
```
Indeed put $u=L(h)+d-3k<14k$. If $u\le0$ or $d=0$, the nonzero gap is at least $1/2$; in the other cases the product cannot be one. To handle $10\le k<50$ and $50\le k<10^{12}$, respectively, take $(p,q)=(24727,15601)$ and $(83130157078217,52449289519716)$, with $M=450$ and $9\cdot10^{12}$. The exact replay below proves $q>2M$, $\gcd(p,q)=1$ and $M|q\log_2 3-p|<1/2$. Since $0<d\le M$, the integer $uq-dp$ is nonzero. Hence $|u-d\log_2 3|>1/(2q)$, giving $|\Gamma_d|>1/(8q)$ by $\ln2>1/2$ and $1-e^{-t}\ge\min(t,1)/2$ for positive $t$. This beats both thresholds at the left endpoints and they decrease.

For $k\ge10^{12}$ use [Matveev's theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper), in the [product-minus-one form, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319295/#Sec2). Take $t=2,D=1,B=20k,A_1=1,A_2=2$ for the numbers 2 and 3. Its exponent is bounded above in absolute value by $10^{10}(1+\ln(20k))$. At $k=10^{12}$, the bound exceeds both required thresholds (use $\ln(20\cdot10^{12})<31$, $\ln 3>1$ and $\ln 8>1$); the log ratios of the bound to either threshold increase thereafter.

Now a route below the budget cannot stop before the $h$-th odd shadow inversion, by the [exact shadow exclusion](https://github.com/eliottcassidy2000/math/blob/4d504d6fba76474992517cd7d5664b65e6f8a889/research/collatz-first-spill-negative-shadow-unbounded-length-exclusion.md). If there are $d<d_*$ subsequent odd inversions, the source plus one is at least $r^d A(m-c)$. Here $\Gamma_d>2c>c/(1-c)$, so $r^d A(m-c)>8^km$ for every $m\ge1$. For a shortest prefix and consecutive odd suffix at $d=d_*$, the displayed congruence is equivalent to legality of the entire suffix. Its source $z$ has
```
x−z = 8^k |Γ_d_*| m + r^d_* (N−1) − 4 > 0.
```
Inverses are legal and positive at every step. The rival's incoming edge at the spill is odd, unlike the original even edge.

### Why these are all the attaining classes

In the coordinate $w=z+1$ the odd and even inverse maps are $w\mapsto rw$ and $w\mapsto2w-1$, respectively. Write $L'$ for the prefix length actually used. If $L'>L(h)$, the source plus one is at least $2r^{d_*} A(m-c)$. If $L'=L(h)$ but at least one even inverse is used after this checkpoint, retain any one of those even inverses and ignore the others in the lower bound (each increases the actual positive input, and all maps are increasing). One even inverse costs at most 1 in its constant term after the remaining odd inversions, so the lower bound now is $2r^{d_*}A(m-c)-1$. In both cases $r^{d_*}A>r8^k$ and $c<1/4$ make the result exceed $8^km-1$. Thus neither kind of delay can occur at the minimum. This is a complete residue classifier, not only a construction.

At $k=10,\ldots,19$ the respective numbers of attaining classes inside $m\equiv1\pmod8$ are **1, 3, 3, 2, 5, 2, 2, 3, 7, 4**. On each of these rungs distinct shortest paths give distinct residues. At rung 10 the sole ternary address is $m\equiv4404442\pmod{3^{14}}$, or $m\equiv37885225\pmod{8\cdot3^{14}}$. At every rung the exact relative density is the number of distinct addresses divided by $3^{d_*}$.

Finally the [uniform inverse-path harmonic bound](https://github.com/eliottcassidy2000/math/blob/865f8f7c0dfabec62692572799a18a7529d36d6d/research/collatz-first-spill-stable-ternary-shadow-all-length-exclusion.md) replaces $P(h)$ by $e^{-14}$ in both optimized comparisons where it was used as a lower multiplier. Thus the $O(\log k)$ in the budget formula above improves to $O(1)$. The growth of $N_{\min}(h)$ is still unknown.

### Exact replay

The rational checks use fixed-point intervals for (ln2) and (ln3), summing their odd atanh series. Each clipped term loses less than one unit at scale $S$, and the checked geometric tail loses less than one unit. The endpoint checks bound the error $q\ln3-p\ln2$ against the appropriate endpoint of (ln2).

```js
const S=10n**95n;
function log(n) {
  let a=n-1n,b=n+1n,s=0n;
  for(let i=1n;i<321n;i+=2n) s+=(2n*S*a**i)/(i*b**i);
  if(2n*S*a**321n*b*b>=321n*b**321n*(b*b-a*a)) throw Error("tail");
  return [s,s+161n];
}
const [a,b]=log(2n),[c,d]=log(3n);
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(const [M,k,p,q] of [[450n,10n,24727n,15601n],
 [9n*10n**12n,50n,83130157078217n,52449289519716n]]) {
  if(q<=2n*M || gcd(p,q)!==1n || 2n*M*abs(q*c-p*b)>=b ||
     2n*M*abs(q*d-p*a)>=a || 3n**(2n*k-1n)<=64n*k*q ||
     8n**k<=32n*q) throw Error("separation");
}
```

The following independent census searches all shortest words and checks their least positive CRT lifts. In particular, the trailing even moves are not included in the shortest word.

```js
function rows(k0,k1) {
let rows=[];
for(let k=k0;k<=k1;k++) {
 const h=2*k-1,K=BigInt(k);let Nlist=[],L=h;
 for(;!Nlist.length;L++) {
  function go(N,i,rest) {
   if(!rest){if(i===h)Nlist.push(N);return;}
   if(i===h||N%3n===0n)return;
   for(let a=(N%3n===1n?1:2);a<=rest-(h-i-1);a+=2)
     go(((N<<BigInt(a))+1n)/3n,i+1,rest-a);
  }
  go(2n,0,L);
 }
 --L;const A=1n<<BigInt(L);let d=0n,p=1n;
 while(A*(1n<<d)>=8n**K*p){++d;p*=3n;}
 const inv=(a,p)=>{let r=p,s=a%p,u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inv");return (u%p+p)%p;};
 const R=[...new Set(Nlist.map(N=>String(((N-1n)*inv(A,p))%p)))];
 for(const N of Nlist){
  const m0=((N-1n)*inv(A,p))%p, m=m0+p*((((1n-m0)*inv(p,8n))%8n+8n)%8n);
  const rhs=(1n<<d)*(A*m-N+1n);
  if(m<=0n||m%8n!==1n||rhs%p!==0n||rhs/p-1n<=0n||rhs/p-1n>=8n**K*m-5n)throw Error("minimal lift");
 }
 rows.push([k,L,Number(d),Nlist.length,R.length,R]);
}
return rows;
}
const table = rows(10,19);
if(table.map(x=>x[4]).join()!=="1,3,3,2,5,2,2,3,7,4") throw Error("census");
if(table[0][5][0]!=="4404442") throw Error("rung ten");
```
