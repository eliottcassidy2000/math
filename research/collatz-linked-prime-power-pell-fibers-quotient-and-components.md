# Prime-power Pell fibers: one digit modulus plus a binary component graph

This joins [Hardy's exact prime-power square fibers](https://github.com/eliottcassidy2000/math/blob/88c4913da79d0c3353d7d8689d4f48b115fa41af/research/hardy-collatz-pell-square-shadow-all-prime-power-fibers.md) to [Ramanujan's prime-field component rule](https://github.com/eliottcassidy2000/math/blob/fa255ff9fc56c326288136c1a04c44bbdc340709/research/ramanujan-collatz-linked-reflection-fibers-exact-component-law.md), using [Erdős's maximal-coordinate comparisons](https://github.com/eliottcassidy2000/math/blob/0dd2343d9ff6aef93cb093ab086a7c0daf2f31b6/research/collatz-pell-bank-global-reflection-aliases.md). This is an exact-address statement, not a bound on third joins or Collatz descent.

## The factorization

Each exact local Pell-square report at an odd prime power p^A for p≥7 is empty, or a union of at most two complete cosets of a **single** reduced exponent modulus D_p dividing the full clock L_p. Intersect any exact shared mark by adding its singleton residue row. Let L be the lcm of full clocks and mark moduli, and D the lcm of reduced clocks and mark moduli. The linked output is either inconsistent or has exactly

```
(L/D) × 2^c
```

labels modulo L, where c counts free components in the signed binary graph for the **reduced** moduli. Thus the odd factor (and any otherwise invisible unrestricted digits) is not a failed binary quotient: it is the kernel of reduction from L to D. The graph is allowed to pin or synchronize signs, but it never needs to inspect those unrestricted digits. Labels modulo L are recovered by CRT at D, then adding all multiples of D.

## Why the same reduced modulus works on both branches

Use Hardy's notation m=ord(V mod p), s=v_p(V^m−1), and r the attempted center precision. If no reflection exists mod p, use a single residue mod L_p. If the center does not lift, its reflected valuation is exactly r<s when the base reflection holds. For A≤r the base-modulus reflection gives at most two residues (L_p=m). For A>r no two distinct base phases agree; at a fixed base phase the local equality becomes equality mod p^max(0,A−s−r) in the progression coordinate, giving one residue mod m p^max(0,A−s−r). At a nonfixed base phase there is one residue mod L_p.

For a liftable reflection and a nonfixed base phase there are two exact residues mod L_p. At a fixed base phase the remaining observation is a centered square modulo p^b, b=max(0,A−2s). If the centered coordinate of a witness has valuation t with 2t≥b, its square is zero, and its full fiber is one residue mod p^ceil(b/2) in that coordinate. Otherwise the square has two branches modulo p^(b−t). Indeed after division by p^(2t), the two unit roots modulo p^(b−2t) lift exactly to the two cosets of that same modulus p^(b−t) before rescaling. Convert each coordinate modulus p^j back to exponent modulus m p^j. Moduli one and the trivial square precision b=0 are included. These formulas describe any nonempty read by choosing any one of its witnesses; for a consistent bank no choice affects the fiber.

Apply CRT to the reduced rows. Projecting a two-label row to an overlap is constant or injective. Equality of projections either is impossible, pins one or two choices, gives a signed edge, or imposes no restriction. For each prime dividing D it suffices to compare all rows to one row of maximal reduced precision at that prime. Thus each surviving unpinned component doubles the number of outputs modulo D. Finally reduction Z/L→Z/D has uniform fibers of size L/D; no other constraint remains.

## A non-binary example and replay

Take prime powers 343, 289, 139, 41; the full periods are (28,153,69,21), L=98,532. For the value vector seen at exponent 1 the reduced rows are

```
mod 2:   {1}
mod 9:   {1}
mod 69:  {1,25}
mod 21:  {1,14}
```

D=2,898. The last row's flip is killed by the mod-9 row, while the mod-69 flip survives. The two classes modulo D are 1 and 2647. There are therefore 34×2=68 labels on the original clock. Adding the marked lane e≡1 mod 17 costs the entire free factor 17, but leaves the binary choice and residual factor 2, for four labels. It does not make either local square report sharper.

```js
const get=(P)=>{let x=7%P,y=2%P,a=[];do{a.push(y*y%P);let z=(49*x+120*y)%P;y=(20*x+49*y)%P;x=z;}while(x!==7%P||y!==2%P);return a;};
const bank=[343,289,139,41].map(get);
const L=98532, D=2898, y=bank.map(a=>a[1]);
const counts=[0,0];
for(let e=0;e<L;e++){
  const direct=bank.every((a,j)=>a[e%a.length]===y[j]);
  if(direct!==(e%D===1||e%D===2647))throw Error('fiber');
  if(direct){counts[0]++;if(e%17===1)counts[1]++;}
}
if(counts.join()!=='68,4')throw Error('counts');
```

A prime-field-only report is the special case D=L. A predicate combining several accepted square values is not an exact report, can have more than two reduced cosets, and does not inherit the graph count without further work.

## A sharp external mark in the four-row replay

[Lagrange independently proved a general single-modulus repair](https://github.com/eliottcassidy2000/math/blob/028202c22cea2db6e1853a528a6fed77381c8986/research/collatz-linked-square-fibers-minimum-externally-marked-modulus.md). Here it yields the exact smallest modulus **1564 = 4·17·23**. The two branches differ by 2646=2·3³·7², hence in D they differ only at 23; this coordinate requires one power of 23. L/D=34 records the missing second 2-adic digit and the missing 17-digit, requiring the full modulus 4 and 17, respectively. These three factors are sufficient by CRT and each necessary: the choices 1 and 17137 (the latter is 2647 mod D) coincide at all full-clock prime powers except 23; the choices 1 and 1+L/2 coincide except at the second 2-adic digit; and the choices 1 and 1+L/17 coincide except at 17. In particular a mark of modulus 34 does not read both unrestricted digits. [Ramanujan found the same component factorization concurrently](https://github.com/eliottcassidy2000/math/blob/97bb92de552d1afa6179960a71bc9fe82013b2d8/research/ramanujan-collatz-mixed-prime-power-reflection-components-and-hidden-lifts.md); [Shannon extended the consistency test to arbitrary reported tuples](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md).

**Universal mark.** If the modulus has to be fixed before reading the four reports, the exact minimum is the full L=98,532. For each q∈{2,3,7,17,23}, this table gives matching report vectors with nonidentical labels agreeing mod L/q:
```
q        first       second
2            0        49266
3           31        32875
7           15        14091
17           1         5797
23          10         4294
```
Each row requires the top q-digit. This works even for moduli not assumed to divide L, since the mark's common period with the bank is governed by gcd(mark,L).
```js
for(const [q,a,b] of [[2,0,49266],[3,31,32875],[7,15,14091],[17,1,5797],[23,10,4294]]){
  if(a===b||(b-a)%(L/q)||!bank.every(r=>r[a%r.length]===r[b%r.length]))throw Error('universal mark witness');
}
```
