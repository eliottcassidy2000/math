# An unconditional parity budget on every later Gilbreath right edge

This is a step on the actual prime-2 wall, using the complete half-gap array from prime 3, not a prime subsequence or a periodic replacement. It combines the [reverse-fold entrance criterion](https://github.com/eliottcassidy2000/math/blob/e9d3f989bc4db3e87287edbc7313dbcd6f4a6da3/research/gilbreath-prime2-reverse-fold-gap-interval.md) with an aligned Pascal rank witness. Crucially the witness applies to **every** later right edge, not just those in a putative failure collar.

Let g_i be the half-gaps, indexed from g_0=(5−3)/2. Let c_t(n) denote the integer at depth t on the right edge of the cone ending at g_n, for 0≤t≤n. Then for every n≥8,431,616 and 0≤t≤2048,
```
#{j≥t : c_j(n) is odd} ≥ 2048−t.
```
The uniform bound is certified by actual primes only through **149,757,877**. In particular every later edge has total charge at least 2048. An early driver c_t(n) is never dominant if t+c_t(n)≤2048. The bound does not assume a gap conjecture or that any earlier row stays binary.

## Coupling the endpoint to one aligned anchor

Let b_i=g_i mod 2, and let a^(t)_i be the row-t parity at left index i. The local recurrence reduces exactly to Δ=1+E in characteristic two. For y≥0, inverse Pascal on the row-t interval ending at i=n−t gives
```
a^(t)_(n−t−y) = Σ_(k=0)^y binom(y,k) c_(t+k)(n) mod 2.
```
This is just Newton interpolation of that row read right-to-left: the j-th difference at its right boundary is c_(t+j). Let P be a power of 2. For fixed t<P, choose the unique s in [0,P−1] with s ≡ n−t−(P−1) mod P. Sample row t at
```
i = s+Pq+u,  0≤q<H, 0≤u<P−t.
```
Then y has low P-digit P−1−u, and its high digit depends only on q. There is no cross-column borrow. By Lucas each odd c_(t+k) contributes one outer product on this rectangle. The rank of its sample matrix is therefore at most the count of odd entries in the tail. This proves the estimate whenever the corresponding anchor has full column rank P−t.

For the anchor, form **2P** columns over F₂, the vectors b_(Pq+j) and b_(P(q+1)+j), 0≤q<H, 0≤j<P. Every consecutive-width-P alignment across one block boundary selects P distinct columns from this same matrix. If all 2P are independent, each alignment has rank P. Differencing t times within that row has full output rank P−t: its P-to-(P−t) matrix is triangular with a unit endpoint at each output. The sample rectangle therefore has rank P−t, for the selected alignment and every t. The anchored raw indices are at most (H+1)P−2, so n≥(H+1)P is ample.

## Consequence for a possible wall failure

The backward entrance map is a sequence of folds |x−c_t(n)|. If every c_t≤1+Σ_(j>t)c_j, its safe inputs are exactly [0,1+Σ c_j] in the nonnegative integers. For t<2048 the rank bound with t+1 gives a guaranteed tail charge of 2047−t regardless of all later comparisons. Thus a prospective failure beyond the anchor must exhibit at least one of:
- the next actual half-gap exceeds 2049;
- a nonbinary right-edge driver c_t≥2 with t+c_t>2048 (equivalently a hot point outside the early diagonal fence).

These are necessary alternatives, not a claim either one actually causes a failure. A bound on the hot depth and height at arbitrary future endpoints, or another replacement for the late driver condition, is still needed. The content of the new budget is that no uncertainty in the late folds can hurt any driver inside the fence.

## Reproducible certificate

The four scales give (P,H,number of half-gaps,last prime,rank):
```
256    532     136448    1820023      512
512    1044    535040    7924541     1024
1024   2068   2118656   34511291     2048
2048   4116   8431616  149757877     4096
```

```js
function anchor(P,extra=20){
 const H=2*P+extra,N=(H+1)*P, X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>4)+1),b=new Uint8Array(N);
 const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 let n=0,last=3;
 for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;}
 if(n<N)throw Error("not enough");
 const D=[], masks=[];
 for(let i=0;i<H;i++)masks.push(1n<<BigInt(i));
 let rank=0;
 for(let s=0;s<2;s++)for(let j=0;j<P;j++){
   let word="";for(let i=H-1;i>=0;i--)word+=b[(i+s)*P+j];
   let x=BigInt("0b"+word);
   for(let i=H-1;i>=0&&x;i--)if(x&masks[i]){
       if(D[i])x^=D[i];else{D[i]=x;rank++;break;}
   }
 }
 return {P,H,N,last,rank};
}
for(const P of [256,512,1024,2048]){
 const r=anchor(P); if(r.rank!==2*P)throw Error(JSON.stringify(r)); console.log(r);
}
```

The prior [two-selector collar rank method](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md) supplies the Pascal-separation idea. The [Collatz endpoint-budget atlas card](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42e/research/collatz-first-hit-endpoint-budget-local-law.md) motivates retaining the physical endpoint through all comparisons. The [Vitali witness matrix](https://github.com/eliottcassidy2000/math/blob/23eac7fe6f1074d99118f94bae35d4f754838504/05-knowledge/results/witness_matrix_deep.out) suggests counting one typed contribution per column direction rather than adding unrelated local budgets. Here a single two-block anchor works at all endpoint residues and avoids a carry rank penalty entirely.
