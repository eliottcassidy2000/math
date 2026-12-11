# Raw Rule 30 reader banks at growing depth: a four-state renewal bound

**Proved.** Take the moving, reflected Rule 30 frame
`G(x)_i = x_(i+2) XOR (x_i OR x_(i+1))`.
Fix the last `2P` sites of an initial word of length `k+2P` to a background `b` and vary its first `k` sites. Write `N_b(k,P)` for the number of distinct **raw** width-`k` words in the resulting row of `G^P`. For `k>=2P`, put `t=k-2P`.

Let `T` be the time for a fair stream to reset the four-state register with transitions `(a,b) -> (b, y XOR (a OR b))` starting from the entire state set. Write `S_j=T_1+...+T_j` for independent copies. Then, simultaneously over every background,

```text
0 <= N_b(k,P)/2^(k-2P) - 1 <= B(P,t)
B(P,t) = 3 sum_(j=1)^P 4^(P-j) Pr(S_j>t).
E[z^T] = 2 h^4 / ((1-h)(1-h-2h^3)),   h=z/2.
```

In particular, `E[T]=10`, `Var(T)=38`. At the unique real `z_*>1` below the first positive pole with `E[z_*^T]=4`,

```text
B(P,t) <= 3*4^P z_*^(-t)/(z_*-1),
z_* = 1.10817419165...,
2+log(4)/log(z_*) = 15.49667245... .
```

For any fixed `c>15.49667245...`, along `P->infinity, k>=cP` the relative error in the raw count is exponentially small in `P`, uniformly in the background. Separately, a uniform raw output word determines **exactly one** possible background except with probability at most `Pr(S_P>k-2P)`. Hence every fixed slope greater than 12 gives exponentially rare ambiguity for a uniform output; at `k=12P+x sqrt(P)+O(1)` the limsup of ambiguity is at most `1-Phi(x/sqrt(38))`. These are sufficient slopes, not critical-slope claims. Uniqueness for most outputs is not uniform relative control of every background count.

## Proof

**Lift.** The output word `y` of one layer and its two left initial bits fix its complete input by moving right with the displayed register. Repeat for all `P` layers. Thus the left pairs, one per layer, parametrize exactly all lifts. Equivalently, feed the original raw output stream into a cascade of `P` two-bit registers: each register emits the newly recovered bit to the next register at the same stream step. Its two initialization bits are sent to the next layer *before* the stream begins; for any fixed choices of all left pairs, this just determines the next layer's state at stream time zero. Conversely, after processing these already known initialization prefixes, the effective cascade may be treated as a subset of the full `4^P` state set. The deepest stream emits positions `2P,...,k+2P-1` of the lifted word (zero-based); its last `2P` emissions are exactly the background when `k>=2P`.

**Freshness.** For any fixed state of the cascade, at the next stream step the deepest emission is the incoming bit XOR some function of previous bits and that state. The same holds at every intermediate layer by induction across layers within the step. Thus any layer's stream after any stopping time for the top stream is a fair stream conditional on the stopped history, using any one fixed reference lift. The final `2P` emissions for a fixed lift are uniform even after conditioning on the prefix of length `t`. That fixed lift alone gives exactly the count `2^(k-2P)` for each background.

**Sequential resets.** Run a full-state reset on layer one. Then at its stopping time start a full-state test for layer two on the common fresh stream, deliberately forgetting any information about layer two's current state. Continue. After `S_j` the first `j` states agree across all lifts. The next waiting time has the fixed law of `T`, independently of the stopped past, by freshness and the stopping-time property. Let `L=min(P,max{j:S_j<=t})`, with `S_0=0`. Conditional on the length-`t` prefix, no more than `4^(P-L)` states remain. Each would hit a specified background with probability `4^(-P)` on the remaining fresh suffix. Use a union bound, then expand
`4^(P-L)-1 = 3 sum_(j=1)^P 4^(P-j) 1{S_j>t}`.
If `L=P`, every lift gives the same background. The exponential bounds follow by the moment method, and the one-sided Gaussian conclusion by the ordinary iid central limit theorem.

**Removing the prefactor P.** This tightens the concurrently derived [Euclid bound](euclid_rule30_raw_reader_inverse_reset_growing_horizons_20261211.md). Tilt the one-layer law to `Pr_*(T=s)=z_*^s Pr(T=s)/4`. Then `4^(-j)Pr(S_j=s)=z_*^(-s)Pr_*(S_j=s)`. Since (T) is positive, a single tilted renewal path visits (s) at most once, so `sum_(j=1)^P Pr_*(S_j=s)<=1`. Sum over `s>t` to obtain the displayed bound without a factor P.

**One-layer law.** Encode a candidate set of the four states 00,01,10,11 by a mask. From mask 15 the reachable nonsingletons and their destinations on 0,1 are:

| mask | 0 | 1 |
|---:|---:|---:|
|15|11|7|
|11|9|6|
|7|11|7|
|9|9|6|
|6|10|5|
|10|8|4|
|5|3|3|
|3|9|6|

Masks 8 and 4 are already singletons. If `f_m` is the waiting-time generating function from mask `m`, each displayed row gives `f_m=h(f_{m0}+f_{m1})`. In particular `f_{11}=f_9=f_3`, `f_{10}=2h`, and `f_5=2h f_9`. The row for 6 gives `f_9=2h^3/(1-h-2h^3)`; the rows for 7 and 15 yield `f_{15}=h f_9/(1-h)`. Differentiate at one for the stated moments. This is the first full-state reset law, not the waiting time for the particular word 0100.

## What the comparison preserves and loses

- The old [August trace-boundary session](https://github.com/eliottcassidy2000/math/commit/1e49e02c5dc9468decda9ca70ebcdb347b868e00) separates fair free trace coordinates from the discarded boundary that selects a particular seed. Here the same triangular principle gives exact fairness **for one lift**, not count equality after the existential union. The [November grammar session](https://github.com/eliottcassidy2000/math/commit/5cf9f6aff1a1dceb95a15740eb83c74cae0cb8fb) similarly keeps physical slot labels while compressing internal states; here the actual suffix is kept when the left lift states merge. This is an automaton-method transfer, not an identification of tournaments and cellular automata.
- In [Černý's original paper, §2](https://dml.cz/handle/10338.dmlcz/126647) the iterated transition is evaluated on a subset of possible machine states rather than on one state. That is the exact finite-state operation used in the table; the probabilistic renewal estimate comes from the cascade's triangular emission, not from a general reset-length theorem.
- The [forward self-slice semigroup result](euclid_random_front_semigroup_synchronization_20261211.md) does not automatically classify *inverse* registers. Over any prime alphabet take `F(a,b,c)=b+c`. Holding its right inputs fixed makes every self slice constant; the inverse register nevertheless maps `(a,b)->(b,y-b)`, so every nonempty word leaves exactly q possible states from the full set. For `k>=2P` the raw count for this rule is `q^(k-P)`, not `q^(k-2P)`: the leftmost effective input of `F^P` is at offset P with coefficient 1, the rightmost at 2P, and the last P outputs depend only on the fixed background.
- A pairwise **raw** overlap has size at most `2*2^(k-2P) B(P,t)`, since on a shared output at least one of the two backgrounds differs from the one fixed lift's background. But raw overlap need not vanish at any width: the all-zero output belongs to both the all-zero and all-one backgrounds for every `P>=1`, from the two constant initial rows. Neither this nor the count estimates apply to discrepancy banks, which XOR the initial reader bit back into the output. Compare the [six-step discrepancy census](riemann_rule30_six_step_nonzero_background_wins_20261211.md).
- No single-seed center-column, Collatz, or GRH claim is made. A next test is to calculate the exponential rate of the *actual* cascade synchronizing time instead of discarding partial state reductions between layers, and to determine if the uniform count threshold is below the sufficient slope above.


## Sharp raw overlap at one layer: triangles with one common word

Use the same increasing-index scan order as the register and number two-bit backgrounds 0,1,2,3 by 00,01,10,11. For `P=1` and every `k>=2`:

- The pair `{2,3}` has **no** common raw word.
- Each other pair has intersection size `Theta(lambda^k)`, where `lambda=1.69562...` is the real root greater than one of `lambda^3-lambda^2-2=0`. This is exponential but strictly below the full raw rate 2.
- The two triangles in the pairwise compatibility graph have exactly **one** common word each. For `{0,1,2}` it is `1^k`; for `{0,1,3}` it is `1^(k-1)0`. There is no four-way overlap.

To check this, process the first `k-2` symbols in the mask graph. The final two input symbols transform the mask into exactly the set of possible last-two-bit backgrounds. The masks of size three that can result are 7 and 11 only, obtained from 15 (empty prefix) or 7, which is reached at positive prefix length only by all ones. The final two symbols for mask 7 are 11 and for mask 11 are 10. Mask 12, or any mask containing it, is never a final mask. For each other pair, at least one of the masks in the primitive component `{9,6,5,3}` admits a two-symbol completion containing that pair; for example mask 9's four completions are 9,6,10,5, and mask 6 completes to mask 3. This component is reachable from 15 via 11 and 9. Its walk matrix has Perron root `lambda`: combine the identical 9 and 3 rows for the positive eigenvector, obtaining `lambda A=A+B, lambda B=C, lambda C=2A`. Outside this component, all nonsingleton walks either loop at 7 (rate 1) or exit to the component or a singleton. Perron–Frobenius and the geometric sum over entrance times give the matching upper and lower rates. This is the raw counterpart of the higher-depth discrepancy examples: even five exponentially large pairwise intersections on four backgrounds say very little about the triangular filling.

## Replay

Node.js; 81,648 lifts checked against the physical forward rule by incidence, 384 exact background counts checked against the bounds and 39 exact generating-function coefficients. Also checks the pair and triple classification by exhaustive mask evaluation at widths 2–14. The counts and subset recurrences are integral; the short probability bound in the replay uses binary fractions.

```js
function row(x,p){for(let i=0;i<p;i++)x=x.slice(0,-2).map((a,j)=>x[j+2]^(a|x[j+1]));return x}
const bits=(x,k)=>Array.from({length:k},(_,i)=>x>>i&1);
const num=x=>x.reduce((s,b,i)=>s+(b<<i),0);
function lift(y,p,s){
 for(let j=0;j<p;j++){
   let a=s>>(2*j)&1,b=s>>(2*j+1)&1,x=[a,b];
   for(const u of y){const c=u^(a|b);x.push(c);a=b;b=c}
   y=x
 }
 return y
}
function trans(m,b){
 let n=0;for(let a=0;a<4;a++)if(m>>a&1)n|=1<<(2*(a&1)+(b^+(a!==0)));return n
}
const single=m=>!(m&(m-1));
let m=new Map([[15,1n]]),a=[],probs=[];
for(let n=0;n<=38;n++){
 let newm=new Map(),hits=0n;
 if(n)for(const [s,c] of m)for(let b=0;b<2;b++){
   const t=trans(s,b);if(single(t))hits+=c;else newm.set(t,(newm.get(t)??0n)+c)
 }
 const z=i=>a[i]??0n;
 const pred=2n*z(n-1)-z(n-2)+2n*z(n-3)-2n*z(n-4)+(n===4?2n:0n);
 if(pred!==hits)throw Error("PGF coefficient "+n);
 a.push(hits);probs.push(Number(hits)/2**n);if(n)m=newm
}
let lifts=0,counts=0;
for(let p=1;p<=3;p++)for(let k=2*p;k<=9;k++){
 const C=1<<(2*p),Y=1<<k,t=k-2*p;
 const direct=new Uint8Array(C*Y),back=new Uint8Array(C*Y);
 for(let b=0;b<C;b++)for(let x=0;x<Y;x++)
    direct[b*Y+num(row([...bits(x,k),...bits(b,2*p)],p))]=1;
 for(let y=0;y<Y;y++)for(let s=0;s<C;s++){
   const x=lift(bits(y,k),p,s);
   back[num(x.slice(k))*Y+y]=1;lifts++
 }
 let sums=new Float64Array(t+1);sums[0]=1;
 let bound=0;
 for(let j=1;j<=p;j++){
   const next=new Float64Array(t+1);
   for(let i=0;i<=t;i++)for(let h=0;h<=i;h++)next[i]+=sums[h]*probs[i-h];
   sums=next; bound+=3*4**(p-j)*(1-sums.reduce((s,x)=>s+x,0));
 }
 for(let b=0;b<C;b++){
   let n=0;for(let y=0;y<Y;y++){
      if(direct[b*Y+y]!==back[b*Y+y])throw Error("lift incidence");
      n+=back[b*Y+y]
   }
   if(n<Y/C||n/(Y/C)-1>bound+1e-10)throw Error("count bound");
   counts++
 }
}
console.log({lifts,counts,pgf:39,first:a.slice(0,10).map(String)});

for(let k=2;k<=14;k++){
 let pair=Array(6).fill(0), triple=Array(2).fill(0), tw=[-1,-1];
 for(let y=0;y<(1<<k);y++){
   let m=15;for(const u of bits(y,k))m=trans(m,u);
   let i=0;for(const p of [3,5,9,6,10,12])pair[i++]+=+( (m&p)===p );
   for(let j=0;j<2;j++){const p=[7,11][j];if((m&p)===p){triple[j]++;tw[j]=y}}
 }
 if(pair[5]||pair.slice(0,5).some(x=>x===0)||triple.join()!=="1,1"
    ||tw[0]!==2**k-1||tw[1]!==2**(k-1)-1)throw Error("overlap at "+k);
 if(k===14&&pair.join()!=="528,447,756,756,447,0")throw Error("pair census");
}
```
