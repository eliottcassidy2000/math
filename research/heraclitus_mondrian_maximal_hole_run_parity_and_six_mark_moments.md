# A parity law for the number of maximal Mondrian rounding runs

[Ramanujan's full finer CRT fiber](https://github.com/eliottcassidy2000/math/blob/7cc7a78a9d6af8e8751c76f2c014d6b02b91961e/research/ramanujan-mondrian-two-prime-four-hole-crt-frequency.md) has mean 2(m!)²/P maximal 2m-hole runs, where P is the product of distinct marked primes p_i>m. [Neményi](https://github.com/eliottcassidy2000/math/blob/95351514163b1999c882b0239aa1aa55a075be46/research/mondrian-maximal-rounding-hole-phase-frequency-three-four-five.md) gives the full law at m=3,4,5. A simpler statistic survives in every dimension and even when difference vectors alias modulo the marked primes.

**Exactly 2m! of the P phase classes have an odd number of maximal runs.** Moreover the odd classes can be recognized without enumerating any permutations. For a phase vector δ, for each e=0,1 solve
```
2 a_i = m−1−e−δ_i  (mod p_i).
```
If the least residues a_i form a permutation of 0,…,m−1 for one e, the count is odd. If neither does, it is even. The test has only two branches. It does not need an assumption that all p_i exceed 2m. It applies to the fixed weak-spacing CRT fiber, regardless of how the marks are assigned to axes.

## Sign-reversing pairing on ownership histories

For each maximal run, the marks own the m holes on each sign bijectively, since p_i>m. Let a_i,b_i be their offsets in the two ordered groups of holes, both in 0,…,m−1. With the choice e of starting sign, the necessary phase is δ_i=b_i−a_i−e mod p_i. Conversely all compatible ownership pairs give different run starts by CRT and uniqueness of ownership. Thus the count is exactly the number of compatible labelled pairs and their e.

On this finite set apply the involution (a,b)↦(m−1−b,m−1−a), leaving e fixed. The difference b−a is unchanged, so the map is defined inside each phase class. Non-fixed pairs cancel modulo two. A fixed point has b=m−1−a, giving the linear test above. Since each marked prime is odd and bigger than m, a_i is uniquely readable for fixed e. Within a starting sign the m! fixed points therefore hit different phases. Across the starting signs, choose a marked prime at least 2m: one exists because there are just m−1 integers strictly between m and 2m. At this prime the two candidate fixed-phase values differ by an odd integer of magnitude at most 2m−1. They cannot agree modulo that prime. Hence the two sets of m! odd classes are disjoint. The remaining class counts may be positive, but are even.

As a check, the m=3 law gives 12 odd classes, precisely the twelve single-run classes. The involution need not fix the *position* of a run when it pairs two histories; only the parity is claimed.

## Exact six-mark moment

For m=6, the entire integer-difference census consists of 62,663 distinct vectors per starting phase. There is no wrap collision between distinct integer vectors within or across phases for any distinct primes >6: each coordinate difference has magnitude at most 11, so the only nonzero wrap sizes are 7 and 11, each usable at most once. A signed sum of those cannot be 0 or ±6, as would be needed to respect the two possible phase sums. Thus the following moments are universal at six marks:
```
number of nonempty classes = 125326
number of odd classes      = 1440
E[N]                        = 1036800 / P
E[N²]                       = 17457120 / P
```
In particular Var(N)=17457120/P−(1036800/P)²; it is not the independent Bernoulli variance over putative ownership pairs. The short replay checks the universal law using the minimum six primes.

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
const m=6,P=[7,11,13,17,19,23],A=perm(Array.from({length:m},(_,i)=>i)),M=new Map();
for(const e of [0,1])for(const a of A)for(const b of A){
 const key=P.map((p,i)=>(b[i]-a[i]-e+p)%p).join();
 M.set(key,(M.get(key)||0)+1);
}
let odd=0,sum=0,square=0;
for(const v of M.values()){odd+=v%2;sum+=v;square+=v*v;}
if(M.size!==125326||odd!==1440||sum!==1036800||square!==17457120)throw Error("phase certificate");

```

No ordinary area-budget winner or square-ladder prime-precision word is being sampled here.
