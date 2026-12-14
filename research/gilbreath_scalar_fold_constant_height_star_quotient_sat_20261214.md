# A scalar fold with height at most 21 recognizes 3-SAT on a star quotient

[Shannon's synthetic unit-output hardness](https://github.com/eliottcassidy2000/math/blob/014dbb613457594869a2c8b3272ac70af99cbad4/research/gilbreath_genuine_scalar_fold_unit_target_strong_hardness_20261214.md) uses a growing state height and logical edges between distinct variable classes. Neither is necessary. The literal chain x←|x−d|, with **seed and target both 1, wheel 3, edit radius 3, all reference and legal edited half-drivers and all heights at most 21**, is strongly NP-complete with conserved exact-span locks. After the locks are contracted the underlying **simple prefix graph is a star**. It is important that this is not the temporal factor graph; the repeated visits are coupled by the fold register. This is a synthetic scalar-fold theorem, not a reduction to real prime right edges or Gilbreath.

## Phase, guards, and locks

Use one class O with perturbation zero and one class X_i per Boolean variable. An occurrence of a class has its prefix perturbation tied to that class's first occurrence by an exact span lock conserving the reference span. An O stay with driver a has edit zero. Consecutive occurrences of O and X_i on an excursion make edits +z_i and −z_i, respectively. Thus every nonloop transition touches O.

The reference label starts at 7. Root stays (2,1,2,1) return the fold seed 1 to 1 and make the label alternate between residues 1 and 2, forcing the common omitted mod-3 class to be zero. At each variable use the guard with reference drivers
`[3,2,1,6,3,3]`
and successive destination classes `[X_i,X_i,X_i,O,O,O]`.
The X_i stays 2 and 1 have edit zero. The two visited reference residues 1 and 2 at X_i force z_i≡0 mod 3. The edited outgoing half-gap 3+z_i must be positive with |z_i|<=3. Thus z_i=3x_i with x_i∈{0,1}. The guard's literal scalar action on input 1 is 1 in both cases. Every other use of a variable will have the same z_i, not an independently chosen label. All blocks begin and end in O at reference residue 1.

## Literal score and absorbing clause flag

The extension over Shannon's radix accumulation is a **two-height reset**. Carry good=1, bad=3 across clauses. Start a clause at either state and sum 6 times each of its three literal truth values.

- Negative literal: excursion O→X_i→O with reference drivers (15,21). At any entry height 1<=h<=15, its literal action is h+6(1−x_i), since the two actual drivers are 15+3x_i and 21−3x_i.
- Positive literal: surround that same excursion with locked root stays 15 and 21. The two extra reflections turn its action into h+6x_i. All intermediate heights used in these formulas are between 0 and 21; h<=15 before every literal.

After the three literals use locked root stays (2,7,6,3). The literal fold table is

| Input state before scoring | 0 true | 1 true | 2 true | 3 true |
| --- | ---: | ---: | ---: | ---: |
| good = 1 | 3 | 1 | 1 | 1 |
| bad = 3 | 3 | 3 | 3 | 3 |

The reset stays visit reference residues 2,1,1,1, so it is compatible with exactly the same wheel as the pins. All scored excursion baselines are multiples of 3, the actual edits are multiples of 3, and all drivers are positive and <=21. The only values with a nonzero edit are on an O/X_i edge. This proves by induction on clauses that the final literal output is 1 precisely when all clauses are satisfied. The initial guards force every possible wheel candidate into the bit domain; conversely every bit assignment gives a physical tape in the wheel algebra. Use only one scalar output condition. There are O(n+m) drivers for n variables and m clauses. All reference labels and exact span values grow at most linearly, the other parameters are constant, and the edited tape itself is an NP witness. This proves strong NP-completeness.

This does not conflict with [Euler's laminar fold solver](https://github.com/eliottcassidy2000/abstract-structures/blob/779a531496982b1d9c6543080c6d170708e03c0c/cards/marked-ray-escape/gilbreath-laminar-real-fold-constant-radius.md) or [Riemann's bounded-reflection solver](https://github.com/eliottcassidy2000/math/blob/874a099709ae81339a05b5533a9cc3e6f3f721c8/research/gilbreath_genuine_scalar_few_reflections_symbolic_wheel_inverse_20261214.md). The variable occurrence locks can cross arbitrarily, and the fold may reflect arbitrarily often. It does show why a two-column Boolean transfer needs occurrence-aware composition; the shape of the contracted prefix graph alone is not enough.

## Bounded occurrence: at most four visits to each leaf

The one-excursion-per-literal layout gives a sparsity refinement complementary to [Shannon's strictly signed cap-15 machine](https://github.com/eliottcassidy2000/math/blob/310fcb08a3526900c6b719b2392e0d472cf501d8/research/gilbreath_scalar_fold_unit_target_driver_cap_15_20261214.md). Clone an original variable once per occurrence in the input 3-CNF. For the clones x_1,...,x_s of that variable, add the two-literal implications (not x_i or x_(i+1)) cyclically, omitting the cycle for s=1. The implications force all the clones equal. Each new variable occurs in at most three literal positions: one original clause and two implication clauses. A two-literal clause uses the same reset table with only the columns 0,1,2. Once the one guard excursion is counted, **each leaf is visited from the root at most four times**. Each variable has at most six prefix occurrences (including the two internal guard stays) and needs at most five conserved equality locks. The root can be locked through consecutive root occurrences. This is a degree-four visitation promise, not a bound on how many locks are simultaneously open; sparse repeated visits can still encode a global constraint graph. The same cap 21 and strong NP-completeness hold under these bounds.

## Replay

All 256 clause subsets on the eight signed three-variable clauses, all eight assignments per subset, the full guard-phase domain for three variables, and the displayed literal and reset identities. All tests use actual absolute subtraction.

```js
const F=(h,a)=>a.reduce((x,d)=>Math.abs(x-d),h);
const mod=(x,p)=>(x%p+p)%p;
for(const h of [1,3])for(let c=0;c<4;c++) {
 const out=F(h+6*c,[2,7,6,3]);
 if(out!==(h===1&&c>0?1:3))throw Error("flag");
}
for(let h=1;h<=15;h++)for(let x=0;x<2;x++){
 if(F(h,[15+3*x,21-3*x])!==h+6*(1-x))throw Error("negative");
 if(F(h,[15,15+3*x,21-3*x,21])!==h+6*x)throw Error("positive");
}
function build(n,C){
 const A=[[0,0]];const stay=(...d)=>d.forEach(d=>A.push([0,d]));
 stay(2,1,2,1);
 for(let j=1;j<=n;j++){A.push([j,3],[j,2],[j,1],[0,6]);stay(3,3);}
 for(const clause of C){
  for(const l of clause){
   if(l>0)stay(15);
   A.push([Math.abs(l),15],[0,21]);
   if(l>0)stay(21);
  }
  stay(2,7,6,3);
 }
 return A;
}
function evalWord(A,z,omit=0){
 let h=1,p=7;
 if(mod(p,3)===omit)return null;
 for(let i=1;i<A.length;i++){
  const [v,d]=A[i],e=z[v]-z[A[i-1][0]],t=d+e;p+=2*t;
  if(t<1||t>21||Math.abs(e)>3||mod(p,3)===omit)return null;
  h=Math.abs(h-t);if(h>21)throw Error("height");
 }
 return h;
}
let masks=0,words=0,omits=0;
const B=Array.from({length:8},(_,j)=>[1,2,3].map((v,k)=>j>>k&1?v:-v));
for(let q=0;q<256;q++){
 const C=B.filter((_,i)=>q>>i&1),A=build(3,C);
 for(let m=0;m<8;m++){
  const bits=[0,...[0,1,2].map(i=>m>>i&1)], z=bits.map(x=>3*x);
  const yes=C.every(c=>c.some(l=>bits[Math.abs(l)]===(l>0?1:0)));
  if(evalWord(A,z)!==(yes?1:3))throw Error("CNF");
  words++;
 }
 masks++;
}
const A=build(3,B);
for(let r=0;r<343;r++){
 const z=[0,r%7-3,Math.floor(r/7)%7-3,Math.floor(r/49)-3];
 for(let o=0;o<3;o++){
 const legal=evalWord(A,z,o)!==null;
 if(legal!==(o===0&&z.every(x=>x===0||x===3)))throw Error("pin");
 omits++;
 }
}
console.log({masks,words,omits});
```
