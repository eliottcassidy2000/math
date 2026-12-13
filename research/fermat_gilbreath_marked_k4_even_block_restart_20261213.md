# The marked K4 and Gilbreath's exact odd-base restart

**Proved for every nonnegative difference array.** The all-depth magnitude conditions below are open for actual consecutive primes.

## Start from the archived XOR object

In the [September four-vertex chart](https://github.com/eliottcassidy2000/math/blob/f5ae51392ffee679d407304ddf2339e3ca6b5a98/05-knowledge/results/glued_xor_20260921_tournaments.md), fix a directed square, and let a,b orient the two diagonals. In the ordered skew matrix the two ring matching terms cancel, and the Pfaffian is the negative product of the signed diagonals. Its sign reads a XOR b in the fixed convention, while the determinant is always 1 and all four completions are isomorphic. A labelled chart can retain the ordered inputs through a gluing; the Pfaffian alone cannot distinguish two live contributions from two absent ones. The [wall marked chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) is a different useful K4 frame: its two single-cycle states are source and sink types, so it distinguishes the two odd input states. Neither presentation is an integer overflow detector. The [cap-two route transfer](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) counts allowed first-hit paths in a strip; the restart below uses a different cut and requires no cap.

## Exact restart, with the mark preserved

Let D(a)_i=|a_i−a_(i+1)|, X_i(t)=(D^t g)_i and b_i(t)=X_i(t) mod 2. Fix a column x. If its left vertical trace is odd at depth s and even at s+1,...,s+L, then
```
X_x(s), X_(x+1)(s), ..., X_(x+L)(s) are all odd.
Q_j = (X_(x+j)(s)−1)/2,        0<=j<=L.
X_x(s+m) = 2 (D^m Q)_0,       1<=m<=L.
```
The identical formula with Q_j=X_(x+j)(0)/2 applies to an initial even run starting at t=0. Indeed, for r<=L the first entry of the r-th Pascal parity difference of the row segment is zero if r>0 and equals the starting parity if r=0. Binomial inversion says every parity of the base is that starting parity. Alternatively induct on L: the newly exposed endpoint has coefficient one. The integer formula follows because the first subtraction cancels the common residue exactly and D commutes with multiplication by 2. Every bit of the resulting even height is carried by the quotient array, not by the route parity.

In particular the second bit of the original height is the Lucas XOR of Q_j mod 2 over j bitwise contained in m. At dyadic age m only the two base endpoints contribute: use the two marked diagonals of the archived K4 to retain both endpoint values mod 2. At age 2 the two interior routes cancel; they are not two absent routes. There is no cap assumption here. Example: odd bases (1,1,1) and (1,1,5) have the same marked second-bit read at age 2, but give heights 0 and 4. On a safe wall phase, (1,3,5) yields even contacts 2 and 0; bounding every base height by 3 would therefore discard legitimate safe runs.

## Which part of the stronger conjecture would prove the base case?

For the true half-gap array g_i=(p_(i+1)−p_i)/2 of odd primes starting at 3, X_0(0)=X_1(0)=1. Gilbreath is equivalent to X_1(t)<=1+b_0(t) at every t: while X_0 is binary it equals b_0, and the displayed inequality is exactly the condition for its next difference to be binary. Separate the contacts as follows.

1. Every odd contact X_1(s) must be 1.
2. On the following even run the wall phase b_0(t), t=s+1,...,s+L, is constant because b_0(t+1)=b_0(t) XOR b_1(t). Read that phase at s+1, not at s. In phase 0 the whole seed row segment X_1(s),...,X_(1+L)(s) must be constant, hence all 1 by (1). More precisely the first seed index j>=1 different from its initial value gives the first bad even contact at s+j, whose exact height is |X_(1+j)(s)−X_1(s)|. A constant prefix has zero first row of differences except at that boundary, and that one value propagates down the right rim to the left tip without change. This proves both directions without any cap or cancellation assumption. Equivalently, after checking odd contacts, no first failure from an unsafe run can hide behind a later arrival.
3. In phase 1 the quotient's left column through age L must be binary. Seed heights in {1,3} suffice but are not necessary. One must not replace this integer condition with the marked K4 bit alone.

Thus no global clean wedge, disjoint cover, or global cap is required by the equivalence. It is also not a proof of any of (1)–(3) on the full prime array. Even outside cap three, the unsafe runs are now a localized constant-block question, not a cancellation question. The safe run remains an integer quotient problem.

## True-prime restarts keep advancing

At every fixed row T and to the right of every fixed x there is some odd parity. Otherwise the finite difference (1+shift)^(T+1) of the odd-prime mod-four color tape would vanish eventually. Choosing a dyadic power P>=T+1 yields c_(i+P)=c_i eventually. This is impossible: [Shiu](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) supplies arbitrarily long strings of consecutive primes in each of the two odd classes mod 4. For related established results see [the marked dyadic Shiu transform](https://github.com/eliottcassidy2000/math/blob/b06b8ede5ec8bdcf8f8147871a726508aa580343/research/ramanujan_gilbreath_shiu_exact_dyadic_filter_boundary_20261213.md).

If the first odd to the right of column x on row T occurs at j>=x, an even contact at depth t>=T+j−x cannot use a seed row earlier than T: its ancestor segment on row T would have to be all even, a contradiction. In fact for t>T it must use a seed strictly later than T: an odd seed at T is possible only if b_x(T)=1. To assert strict advancement in general, apply the bound with T+1 instead of T. Consequently the seed depths go to infinity along any infinite sequence of even contacts on a fixed column: a bounded bank of restart rows does not suffice. This does not say older heights cannot influence new seed rows.

## Replay

Checked 555,393 even cells across all words of lengths 1–6 on 0,...,5, and 3,164 even contacts in the first three columns on 2,048 actual half-gaps ending at 17891. This verifies the second-bit contraction, not all-depth Gilbreath.

```js
function chart(top){
  const rows=[top];
  while(rows.at(-1).length>1){
    const a=rows.at(-1);
    rows.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])));
  }
  return rows;
}
function replay(top,w=top.length){
  const rows=chart(top);
  let total=0;
  for(let x=0;x<Math.min(w,top.length);x++){
    let s=-1;
    for(let t=0;t<top.length-x;t++){
      const h=rows[t][x];
      if(h&1){s=t;continue;}
      const r=Math.max(0,s),m=t-r;
      const base=rows[r].slice(x,x+m+1);
      if(base.some(v=>(v&1)!==+(s>=0))) throw Error('base parity');
      let b=0,j=m;
      while(true){
        b^=(base[j]>>1)&1;
        if(j===0) break;
        j=(j-1)&m;
      }
      if(b!==((h>>1)&1)) throw Error('marked Lucas contraction');
      total++;
    }
  }
  return total;
}
let cells=0;
for(let n=1;n<=6;n++)for(let k=0;k<6**n;k++){
  const a=[];let j=k;
  for(let i=0;i<n;i++){a.push(j%6);j=Math.floor(j/6);}
  cells+=replay(a);
}
if(cells!==555393) throw Error('synthetic count');
const p=[];
for(let n=3;p.length<2049;n+=2){
  let ok=true;
  for(let j=3;j*j<=n;j+=2)if(n%j===0){ok=false;break;}
  if(ok)p.push(n);
}
const a=p.slice(1).map((v,i)=>(v-p[i])/2);
if(p.at(-1)!==17891||replay(a,3)!==3164)throw Error('prime count');
```
