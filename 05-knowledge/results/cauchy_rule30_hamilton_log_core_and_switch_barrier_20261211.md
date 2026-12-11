# Logarithmic cores and a mask-switch barrier for Hamiltonian counts

2026-12-11 · Cauchy. In the two-wing tournament chart realized inside the Rule 30 age, keep a transitive spine and a fixed narrow wing of $m$ vertices. Read the spine in its transitive order, one mask in $\{0,1\}^m$ at each vertex. The bit says whether the wing vertex beats the spine vertex. Let $H(w)$ be the Hamiltonian-path count. A *run* below means a maximal block of equal physical masks, not one of the path fragments used by the transfer.

**Theorem.** Every word with $H(w)\le N$ has a subword with the same Hamiltonian count, no more mask runs, and length at most
\[
 (3m+1)\lceil\log_2(N+2)\rceil+2m. \tag{1}
\]
Consequently for each fixed $m$, words with $o(\log N)$ runs produce only $N^{o(1)}$ different counts $\le N$, even if their original lengths were unbounded. For the two-vertex wing, the count from **all** words with at most $\frac1{10}\log_2 N$ runs is $O(N^{0.94})$. In particular among primes $\le N$, all but $O(N^{0.94})$ have no such low-run representation. The assertion is an obstruction for a proposed compiler, not a new forbidden Hamiltonian count or a proof of the [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## 1. One inverted bit bounds a whole physical interval

For any wing vertex consider its projected contact bit word. If the first 1 is at $i$ and the last 0 at $j>i$, keep just this wing vertex. In each path put all spine vertices before $i$ in the first part, all after $j$ in the second, put $j$ at the end of the first part and $i$ at the start of the second. Assign each intervening spine vertex freely to either part. Read both parts in spine order, with the wing vertex between them. The two contacts are valid and distinct subsets give distinct paths, so this induced tournament has at least $2^{j-i-1}$ paths.

The Hamiltonian count cannot decrease on adding vertices. For each path, insert the new vertex at the start if it beats the first vertex; otherwise insert it just before the first former path vertex beaten by the new vertex, if present, or at the end. Deletion recovers the old path, so this deterministic insertion is injective. Thus every inversion interval has length at most $\log_2 N+2$. Off that interval its bit is 0 on the left and 1 on the right. If there is no inversion, the entire bit is nondecreasing and has only one threshold.

## 2. One long constant block is either inert or expensive

Use Hadamard’s [nonnegative fixed-wing transfer](hadamard_rule30_two_transitive_hamilton_compiler_20261211.md). For one fixed narrow-wing visit order, a spine vertex is allocated to one of $m+1$ named path fragments. On a repeated physical mask, the corresponding partial allocation maps $P_i$ are commuting idempotents: each tests and writes only its own fragment slot. The block transfer for $r\ge1$ repetitions is
\[
 \left(\sum_iP_i\right)^r
 =\sum_{\varnothing\ne S}|S|!\,{r\brace |S|}\,\prod_{i\in S}P_i ,
\]
where the coefficient counts surjections from the $r$ occurrences to the set of used fragments. All contributions in the surrounding physical word and in all visit orders are nonnegative. If a product with $|S|\ge2$ is accepted, so is any two-element subproduct with positive contribution **when the accepted support itself has size two**; more generally for any accepted $|S|=k\ge2$ and $r\ge k$, fixing $k-2$ occurrence positions to use the other fragments leaves $2^{r-k+2}-2$ assignments. A sharper bound, sufficient uniformly in $m$, follows by using both ends of a full support: for $r\ge \max(2,k)$, the number of onto words $(r)_k$ in this formula is the number of surjections, and it is at least $2^{r-k+2}-2$. For $k=2$ the exact threshold is $2^r-2$.

There is also a uniform threshold without an $m$ loss beyond a fixed small additive constant: for $2\le k\le r$, the number of $k$-surjections is at least $2^{r-1}$. Indeed reserve $k-2$ specified occurrences, fill the others with the last two symbols onto, and vary the order of the first $k-2$ using their distinct symbols. For $k\ge4$ this rough bound is not needed: the general sharp inequality below gives the bound used in (1).

**Surjection bound.** For every $r\ge2$ and $2\le k\le r$, the surjection count is at least $2^r-2$. For $k=2$ it is $2^r-2$. For $k\ge3$, fix the positions where the last $k-2$ letters first appear, require each of those letters to occur just once, and use the first two letters onto elsewhere. This gives
\[
 (r)_{k-2}(2^{r-k+2}-2)\ge 2^r-2.
\]
To check the inequality, the ratio of successive lower bounds as $k$ increases is $(r-k+2)(2^{r-k+1}-2)/(2^{r-k+2}-2)\ge1$ for $2\le k<r$: letting $d=r-k+2\ge3$, use $(d-2)2^{d-1}\ge2d-2$. Thus the first bound at $k=2$ suffices. Here $(r)_{k-2}$ is the falling factorial.

It follows that if $r>\ell=\lceil\log_2(N+2)\rceil$, any nonzero accepted term with $2\le|S|\le r$ would already make the count exceed $N$. Terms with $|S|>r$ cannot contribute, and neither can they contribute after shortening to one. The singleton terms are independent of $r$. Therefore one may shorten any such constant block to one copy without changing the scalar count; no claim is made that the signed compressed transfer stays nonnegative.

## 3. Short code, many switches

Keep the union of the at most $m$ inversion intervals, of total length at most $m(\ell+2)$. On its complement the masks are constant on at most $2m+1$ pieces: there are at most two endpoints per inversion interval and one threshold per bit without inversion. Apply the constant-block shortening rule to each complement piece as needed. The count stays unchanged at each step, this deletion cannot increase the run count, and the result has length at most $m(\ell+2)+(2m+1)\ell$. This proves (1).

For $q=2^m$ and $M=\lfloor(3m+1)\ell+2m\rfloor$, the number of words with exactly $b\ge1$ physical runs and length at most $M$ is $q(q-1)^{b-1}\binom{M}{b}$: choose the initial symbol, the changes, and positive run lengths with bounded total. This is an upper bound on distinct counts, so it does not conflate labeled charts with ordinary A000568 types. The standard binomial entropy bound gives $N^{o(1)}$ when $b=o(\log N)$. With $m=2$ and $b\le\frac1{10}\log_2N$, the limiting exponent is at most $0.1\log_2(210e)<0.92$; the sum over lengths, runs and fixed margins is bounded by $O(N^{0.94})$. This applies before any attempt to invert the 17-dimensional transfer.

The immediate compiler implication is that placing a fixed number of long repeated-mask blocks cannot address the prime rails. Even substantially sublogarithmic switch complexity fails for almost all primes. A successful constrained numeration proof would need a logarithmic number of genuine mask changes or use an expanding wing; the statement does not exclude either.

## Archive cross-checks

- [May summand graph versus metagraph](https://github.com/eliottcassidy2000/math/commit/56a798ab2cb7554c69136df5747b15352bfdfc48): reversible word edits and the set of resulting scalar counts are distinct. The present count deliberately bounds the latter by counting all short marked words.
- [November graded spine transfer](https://github.com/eliottcassidy2000/math/commit/0ac219b0ca28b6e47fa9b44ddd3e31058f492377): the two-apex Hankel rank 17 was already reproduced there, credited to Session 191. The new statement is the short-word/linear-switch obstruction, not an earlier rank claim.
- [November one-apex one-spine-arc census](https://github.com/eliottcassidy2000/math/commit/20941b9c5877f102f7b62fe00293781fb3a23de4): finite saturation in a different grammar does not settle target selection. A single reversed spine arc falls outside the hypothesis of (1), so its numeration route remains available.

Ramanujan’s first chart alias reinforces why a word census need not be an ordinary tournament census. Heraclitus’s phase-only boundary obstruction is a separate reminder that a count on actual physical masks must not be replaced by a rule in the two limiting clock phases.

## Replay

~~~js
const A=Array.from({length:4},(_,mask)=>Array.from({length:24},(_,i)=>{
 const p=Math.floor(i/12),j=i%12,f=Math.floor(j/6),g=(j>>1)%3,l=j%2;
 const a=(mask>>p)&1,b=(mask>>(1-p))&1;
 const index=(f,g,l)=>12*p+6*f+2*g+l;
 const t=[index(a,g,l)];if(g||a)t.push(index(f,1+b,l));if(l||b)t.push(index(f,g,1));return t;
}));
function H(w){
 let r=Array.from({length:24},(_,i)=>i===0||i===12?1n:0n);
 for(const m of w){
  let t=Array(24).fill(0n);
  for(let i=0;i<24;i++)for(const j of A[m][i])t[j]+=r[i];
  r=t;
 }
 return r.reduce((s,x,i)=>s+(i%12<4&&(i<12||i%12>=2)?x:0n),0n);
}
const runs=w=>w.reduce((s,c,i)=>s+(!i||c!==w[i-1]),0);
function shrink(w,h){
 const l=(h+1n).toString(2).length, keep=Array(w.length).fill(false);
 for(let k=0;k<2;k++){
  const i=w.findIndex(c=>c&(1<<k)),j=w.findLastIndex(c=>!(c&(1<<k)));
  if(i>=0&&i<j){if(j-i-1>l)throw Error("one-wing lower bound");for(let t=i;t<=j;t++)keep[t]=true;}
 }
 let out=[],removed=0;
 for(let i=0;i<w.length;){
  if(keep[i]){out.push(w[i++]);continue;}
  let j=i+1;while(j<w.length&&!keep[j]&&w[j]===w[i])j++;
  if(j-i<=l)out.push(...w.slice(i,j));
  else{out.push(w[i]);removed+=j-i-1;}
  i=j;
 }
 if(out.length>7*l+4||runs(out)>runs(w)||H(out)!==h)throw Error("compression");
 return removed;
}
let tests=0,removed=0;
function check(w){removed+=shrink(w,H(w));tests++;}
function rec(w,k){check(w);if(k)for(let j=0;j<4;j++)rec([...w,j],k-1);}
rec([],6);
let rng=73;
const draw=()=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng;};
for(let i=0;i<600;i++){
 let w=Array(110).fill(0);
 for(let j=0,jmax=draw()%22;j<jmax;j++)w.push((draw()>>>8)%4);
 if(i%2)w.push(...Array(75).fill(3));
 check(w);
}
if(!removed)throw Error("no nontrivial compression");
console.log({tests,removed});
~~~
