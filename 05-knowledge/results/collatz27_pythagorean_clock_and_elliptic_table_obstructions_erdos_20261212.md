# Collatz 27, odd Moore cycles, and three different group tables

**PROVED** operation dictionaries with **FINITE-EXACT** examples. None identifies a chosen inverse branch with the forward Collatz orbit, and none implies Collatz convergence or constructs an absolute shtuka.

## 1. The actual seed and the inverse clock are different

The [archived descent record and odd-leg ray](micro_macro_descent_atlas_20261205/COLLATZ-27-RECORD-BASIS-AND-OFF-DIAGONAL-POWERS.md) gives the scope precisely. Ordinary Collatz from 27 first drops to 23 at step 96, reaches 1 at step 111, and peaks at 9,232. The odd-to-odd first jump is 27→41. The same residue modulo 81 does not force that excursion: 189 falls below itself in three ordinary steps, at 142. In fact the full 59-shortcut descent prefix is a binary cylinder and can be imposed separately from its ternary residue. What follows is not an explanation of that forward record.

Fix an odd target y prime to 3. Its odd predecessors have form x=(2^a y−1)/3 for one parity of a. Increase a by two, and x is sent to 4x+1. At every m≥1, x↦3x+1 bijects the residue states mod 3^m with the principal units mod 3^(m+1) and conjugates the clock to multiplication by 4. The latter has order 3^m, since v₃(4^j−1)=1+v₃(j). This refines the operation already used for [Collatz inverse rays](collatz_bugs_20260925.md); it is a cycle on addresses, never a cycle on positive predecessor heights. The seed 27 is an inverse leaf in the odd graph, because every odd-to-odd output is prime to 3. It is also one member of the inverse ladder to target 41.

A new finite steering read complements the one-branch clock. For a shortcut branch word with k odd steps, its map modulo 3^k is constant. A reset target must be a unit: following the last odd step, halving cannot introduce a factor of 3. Conversely, to target a unit y, unwind the final odd step and e ensuing even steps, sending it back to (2^(e+1)y−1)/3 modulo 3^(k−1). Among 0≤e≤3, the two choices with the right parity make the numerator divisible by 3; at most one also makes it divisible by 9. Thus choose a unit predecessor and iterate. At the last ternary digit, an exponent e≤1 suffices if the initial state is unrestricted. A reset with k odd steps always exists in at most 4k−2 shortcut steps.

For **27**, the exact length histogram across the 18 unit targets, for lengths 3 through 9, is **1,3,3,4,4,2,1**. The unique hardest target is 25, attained by the shortest word 101100000 (1 means use the odd branch). If a word has more than three odd steps, discard everything before its last three; its reset target is unchanged because that suffix is itself constant. At the actual seed, the short word 1101 resets to 20, a different target. More generally, the replay computes exact worst lengths 4,7,10,12,14,17,19,21,23,25 for one through ten inverse stages preserving a unit at the final mod-3 state. Compose ten-stage blocks and finish off the last digit to get a uniform upper bound **25⌊(k−1)/10⌋+4((k−1) mod 10)+2**. The recurrence minimizes over trailing even counts; the greedy bound above allows truncation at 4b for b remaining stages without losing a shortest word. Each word imposes a binary residue guard, separate by CRT from this ternary address choice. This does not allow a fixed positive integer to pick its own branches.

## 2. The same clock in an odd Moore graph and on Pythagorean triples

The undirected graph of immediate successor and predecessor addresses is C_(3^m). More generally a connected simple graph of degree at most two and diameter d has at most 2d+1 vertices; the odd cycle C_(2d+1) realizes equality. So C₂₇ is a degree-two Moore graph of **diameter 13**, not a diameter-two Moore graph (that is C₅). The clock picks a directed generator; the undirected Moore bound by itself does not prefer length 27. For a cyclic index j, let P be its binary shift-permutation matrix. P+Pᵀ is the undirected cycle matrix, while

    A = P + P² + ··· + P^d

is the binary adjacency matrix of the carousel tournament on 2d+1 vertices, with A+Aᵀ=J−I. The generator is recoverable without labels: among arcs x→y the ones of cyclic separation k have d−k common out-neighbors, so the maximum d−1 picks out the step-one arcs. Thus the square matrix and tournament preserve the marked successor structure here, not arbitrary matrix multiplication. At size 27 the count is 12 on successor arcs, against Paley(27)'s constant six.

There is a valuation law behind the [archived Gaussian rotation geometry](collatz_mod6_20260917_pythagorean_semicircle.md). For a primitive integer right triangle (a,b,c), exactly one leg is divisible by 3, while c is a unit at 3. Write h for the valuation of the divisible leg. Over the Gaussian ring modulo 3^r, let z=(a+bi)/c. It has norm one and reduces to one of ±1,±i. Its distance to that root of unity has valuation h: the small coordinate has valuation h, and the correction to the unit coordinate has valuation 2h by the equation of the circle. Hence z⁴−1 has valuation h (4 is a unit and the fourth-power derivative is a unit). Cubing a principal unit raises that valuation by one, by expanding (1+w)³; an exponent prime to 3 leaves it unchanged. Therefore

    order of z⁴ modulo 3^r = 3^max(0,r−h).

This supplies a sharp three-scale distinction. The triples **(3,4,5), (9,40,41), (27,364,365)** first have odd rotation period 27 modulo **81, 243, 729**, respectively. The middle hypotenuse is the actual first odd successor of 27; the third triple has leg 27. The 3–4–5 rotation therefore gives the first exact dictionary: 4^j↔z^(4j) modulo 81, inducing the same C₂₇ clock. More generally at m address digits use the triple's rotation modulo 3^(m+h).

## 3. Elliptic addition tables: same size, different retained structure

For an odd-order abelian group, the addition table turns into a binary Cayley tournament by using the difference Q−P and choosing one from every nonzero pair {g,−g}. Conversely, without the table one cannot infer the translations from the binary matrix. Here is a concrete 27-point test with elliptic curves: over F₁₉,

* y²=x³+5 has group C₉×C₃ (one identity, eight order-three points, eighteen order-nine points);
* y²=x³+2x+1 has group C₂₇ (order histogram 1,2,6,18 at orders 1,3,9,27).

The latter gives a literal elliptic version of the clock: choose any point G of order 27 and send 4^j to [j]G. For the former, no single translation has order 27. Over either table, the **same nonflat tournament** is available: write three ternary digits, low first, and orient by whether the difference in the first differing digit is +1. Coordinatewise addition (C₃³), carry in the first two digits only (C₉×C₃), and full carry (C₂₇) all preserve this rule. Before the first difference the carries agree, so the deciding difference is unchanged. This is the same lexicographic tournament and binary matrix for three distinct group laws, not an equivalence of the laws. Its outdegree is 13, but the common out-neighbor count is 4,10,12 according to the first differing digit; thus it is not Paley. This extends the [archived field/ring split](collatz27_field_ring_folded_tournament_recursions_20261205/README.md) to intermediate carry and explicit elliptic point tables.

There is an even stronger obstruction: neither elliptic group supports **any** translation-invariant doubly regular tournament. Here is a short check of this special case of the [abelian skew Hadamard difference-set obstruction](https://cse.hkust.edu.hk/faculty/cding/JOURNALS/jct071.pdf). Let w(g) be the oriented sign, zero at 0. A flat doubly regular selector would give WWᵀ=27I−J, so each nontrivial Fourier coefficient of w would be ±3√−3. Galois at a unit t of the exponent acts on this square root by +1 for t≡1 mod3, −1 for t≡2, since √−3=ζ₃−ζ₃⁻¹. Applying the same Galois map to the character sum and using Fourier inversion forces w(tg)=χ₃(t)w(g), with χ₃ this sign.

If a character takes a primitive 3^h-th root on a group element of order 3^h, for h≥2, the contribution of its cyclic generators cancels: group t modulo 3^(h−1), so χ₃(t) is constant and the three root values sum to zero. For C₂₇ a primitive character therefore gets contributions only from the order-three pair, yielding magnitude √3, not √27. For C₉×C₃ any order-nine character is primitive on every order-nine element, leaving only K=G[3]. There are six distinct restrictions to K of the order-nine characters (first parameter nonzero modulo 3, second arbitrary). Each would have squared magnitude 27, while the entire Parseval sum on K is 9·8=72. Contradiction. Paley(27) does achieve flatness on the elementary abelian additive table, so losing a marked multiplication table is not the same as preserving its character geometry.

The obstruction can be quantified without changing the group. For a skew orientation define λ(t) as the number of common out-neighbors of 0 and t, and measure the energy Σ_(t≠0)(λ(t)−6)². For t≠0, expanding the two out-neighbor indicators gives λ(t)=(25+Σ_x w(x)w(x−t))/4; the linear terms cancel at the two excluded vertices. The census of all 8,192 skew masks for each named table gives:

| Group table | Minimum energy | Minimizers | Minimum maximum deviation from six |
|---|---:|---:|---:|
| C₂₇ | 16 | 36 | 1 |
| C₉×C₃ | 12 | 72 | 1 |
| C₃³ | 0 | 288 | 0 |

Thus the two elliptic tables can both get within one per pair, but cannot match the distribution of deviations, let alone Paley flatness. This is an exact named Cayley-mask census, not a count up to unrestricted tournament isomorphism.

## Exact replay

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m);};
const mod=(x,q)=>(x%q+q)%q;
function inv(x,q){return R(q).find(v=>mod(v*x,q)===1);}
function mul([a,b],[c,d],q){return [mod(a*c-b*d,q),mod(a*d+b*c,q)];}
const triples=[[3,4,5,1],[9,40,41,2],[27,364,365,3]];
const orders=[];
for(const [a,b,c,k] of triples){
 const row=[];
 for(let r=1;r<=7;r++){
  const q=3**r,z=[mod(a*inv(c,q),q),mod(b*inv(c,q),q)],h=mul(z,z,q),w=mul(h,h,q);
  let v=[1,0],n=0;do{v=mul(v,w,q);n++;}while(v[0]!==1||v[1]);
  ck(n===3**Math.max(0,r-k),"Pythagorean period");
  row.push(n);
 }
 orders.push(row);
}
for(let k=1;k<=6;k++){
 const q=3**k,seen=new Set();let x=0;
 do{ck(!seen.has(x),"Collatz residue ladder");seen.add(x);x=mod(4*x+1,q);}while(x);
 ck(seen.size===q,"Moore length");
}
function dist(k,keep=false){
 let A=keep?[999,0,0]:[0],M=A.length;
 for(let b=1;b<=k;b++){
  M*=3;const B=new Int16Array(M).fill(999);
  for(let y=1;y<M;y++)if(y%3){
   let z=2*y%M;
   for(let e=0;e<=4*b;e++,z=2*z%M)if(z%3===1)
    B[y]=Math.min(B[y],1+e+A[(z-1)/3]);
  }A=B;
 }
 return [...A].map((d,y)=>[y,d]).filter(([y])=>y%3);
}
const D=dist(3),bins=R(7).map(j=>D.filter(([u,d])=>d===j+3).length);
ck(bins.join()==="1,3,3,4,4,2,1"&&D.find(([y,d])=>d===9)[0]===25,"27 reset histogram");
const dn=R(10).map(i=>Math.max(...dist(i+1,true).map(([y,d])=>d)));
ck(dn.join()==="4,7,10,12,14,17,19,21,23,25","ten-stage bound");
const N=x=>mod(x,19), hist=[];
for(const [a,b] of [[0,5],[2,1]]){
 ck(N(4*a**3+27*b*b)!==0,"nonsingular");
 const V=[null];for(let x=0;x<19;x++)for(let y=0;y<19;y++)if(!N(y*y-x*x*x-a*x-b))V.push([x,y]);
 function add(P,Q){
  if(!P||!Q)return P||Q;
  const [x,y]=P,[u,w]=Q;if(x===u&&!N(y+w))return null;
  const t=N(x===u?(3*x*x+a)*inv(2*y,19):(w-y)*inv(u-x,19)),z=N(t*t-x-u);
  return [z,N(t*(x-z)-y)];
 }
 const H={};for(const P of V){let n=1,Q=P;while(Q){Q=add(Q,P);n++;ck(n<=27,"point order bound");}H[n]=(H[n]||0)+1;}
 hist.push(H);
}
ck(JSON.stringify(hist)==='[{"1":1,"3":8,"9":18},{"1":1,"3":2,"9":6,"27":18}]',"elliptic groups");
console.log({orders,bins,dn,hist});
const V=R(27), ops=[
 (x,y)=>mod(x-y,27),
 (x,y)=>mod(x-y,9)+9*mod(Math.floor(x/9)-Math.floor(y/9),3),
 (x,y)=>[1,3,9].reduce((a,b)=>a+mod(Math.floor(x/b)-Math.floor(y/b),3)*b,0)
];
const energies=[];
for(const d of ops){
 const P=V.filter(x=>x>0&&x<d(0,x)),D=V.map(t=>V.map(x=>d(x,t)));let best=Infinity,count=0,peak=Infinity,pc=0;
 for(let m=0;m<8192;m++){
  const w=V.map(()=>0);P.forEach((x,i)=>{w[x]=m>>i&1?1:-1;w[d(0,x)]=-w[x];});
  const L=P.map(t=>(25+V.reduce((a,x)=>a+w[x]*w[D[t][x]],0))/4-6);
  const e=2*L.reduce((a,x)=>a+x*x,0),k=Math.max(...L.map(Math.abs));
  if(e<best){best=e;count=0;}if(e===best)count++;
  if(k<peak){peak=k;pc=0;}if(k===peak)pc++;
 }energies.push([best,count,peak,pc]);
}
ck(JSON.stringify(energies)==="[[16,36,1,36],[12,72,1,72],[0,288,0,288]]","minimum flatness energies");
console.log({energies});
```
