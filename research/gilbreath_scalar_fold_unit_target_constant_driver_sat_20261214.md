# Three-state clause machine in a genuine scalar fold, with driver cap 21

This strengthens the [polynomial-height scalar-fold reduction](gilbreath_genuine_scalar_fold_unit_target_strong_hardness_20261214.md): **at wheel 3, radius 3, fixed seed 1 and cap 21 on both reference and perturbed drivers, deciding whether an actual scalar fold can reach 1 under exact span locks is NP-complete.** The fold only ever uses x↦|x−d|. Unlike the packed-score reduction, this does not depend on high branch margins or growing heights. The hard instances have arbitrarily crossing locks; the [laminar solver](https://github.com/eliottcassidy2000/abstract-structures/blob/779a531496982b1d9c6543080c6d170708e03c0c/cards/marked-ray-escape/gilbreath-laminar-real-fold-constant-radius.md) is unaffected. The wheel guards are on synthetic increasing labels, not a consecutive-prime difference triangle.

## A three-state program using absolute subtraction

First use units in which the available machine states are (dead, live-unsatisfied, live-satisfied)=(2,0,4). For a bit b∈{0,1} use a fixed program of five drivers per literal:

    positive b : (4+b,4−b,4,6+b,2−b)
    negative b : (4,4+b,2−b,3+b,5−b)

Direct substitution on the three states shows that either program is the identity if the literal is false, and maps (2,0,4) to (2,4,4) if true. After each clause apply drivers (1,3); they map (2,0,4) to (2,2,0). Thus a satisfied clause returns a live state to unsatisfied for the next clause; an unsatisfied clause goes dead; dead is absorbing at these boundaries. Starting at 0, the final state is 0 exactly when all clauses are satisfied.

Now multiply each machine driver by 3 but start the physical machine at **1**, not 0. Nearest-integer division by 3 commutes with |h−3d| for any nonnegative integer h. The physical height remains nonzero modulo 3, so none of the machine computations is a tie. At each boundary successful height 0 in the small machine corresponds to physical height 1; dead corresponds to 5 or 7. This explains why the decision uses a literal unit output, without a packed score or terminal read. Physical machine drivers are at most 21, and the fold cannot exceed the largest driver or its initial height.

## Implement bits by exact span locks and a shared wheel

Use [the two-stay bit pins](https://github.com/eliottcassidy2000/abstract-structures/blob/3fafacbaf3ff87604af286017cd962978e6d08bc/abstract-concepts/gilbreath-one-exact-margin-clique-constant-wheel-radius.md). Start the increasing reference labels at 7. Every logical prefix names either a root of perturbation zero or a bit class X_v. Exact conserved-span locks identify all occurrences of each name, even when their intervals cross. At the root, then at each variable, pin by two zero-edit stays with half-gaps 2 and 1. The reference residues at these stays are 1,2,1 modulo 3. The common omitted residue is thus 0 and each X_v is 0 modulo 3. For each variable use a guard trip from root and back with drivers 3+X_v and 6−X_v; positivity and radius 3 give X_v=3b for a bit b. These trips contain the variable pins and are otherwise on the same reference residue.

At the end of the guards the physical height is at most 9. Apply six or seven copies of the locked driver pair (2,1). Its map subtracts 3 at any h≥3, sends 2 to 1 and swaps 0 and 1. The parity after the guards is known from seed plus the sum of the reference drivers because all trips close and all edits telescope to zero. Choose six or seven copies to make the resulting parity odd; the resulting height is exactly 1. Every reset pair is a wheel-legal root pin.

For the machine, every variable pair 3(a+b),3(c−b) is the excursion root→X_v→root with baselines 3a,3c. Each constant driver is a root stay. All reference residues in the machine remain 1 modulo 3, and all edits are multiples of 3, so there are no extra wheel exclusions. The literal gates use only positive excursions, not a negative copy of a bit. The recipe is linear in clause and variable counts; the only nonlocal restrictions are exact span locks. It encodes 3-SAT, and an edited tape is a polynomial certificate. With all local numerical parameters fixed, the hardness cannot come from large heights.

The machine construction repurposes three earlier moves: the [guarded Zeckendorf tape](https://github.com/eliottcassidy2000/math/commit/97515b351557658eb505969130dba85fed8e9cea) separates a short stored address from its activity; the [Collatz two-clock source address](https://github.com/eliottcassidy2000/math/blob/8d4c960de0a564526585841438261b96d3fcf1ce/05-knowledge/results/source_address_two_clocks_20261004.md) motivates retaining the residue as well as coarse height; the [Paley-27 operation-dependent register](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c) motivates compiling only the needed two literal operations, each with exact return to the same phase.

## Replay

All 2,048 assignment/formula combinations for the 256 subsets of the eight oriented three-variable clauses. The code tests the actual physical scalar fold and wheel for each assignment; 255 of the 256 clause banks are satisfiable.

```js
const F=(h,...d)=>d.reduce((h,v)=>Math.abs(h-v),h),mod=x=>(x%3+3)%3;
function literal(x,pos){return pos?[4+x,4-x,4,6+x,2-x]:[4,4+x,2-x,3+x,5-x];}
for(const h of [2,0,4])for(const x of [0,1])for(const p of [0,1]){
 const sat=p?x:1-x,expected=h===0&&sat?4:h;
 if(F(h,...literal(x,p))!==expected)throw Error("literal");
 for(const err of [-1,1])if(3*h+err>=0){
  let live=3*h+err;
  for(const j of literal(x,p)){if(live===3*j)throw Error("tie");live=Math.abs(live-3*j);}
  if(Math.round(live/3)!==expected)throw Error("lift");
 }
}
function make(n,clauses){
 let t=[{v:0,d:0}];
 function add(v,d){t.push({v,d});}
 function pin(v){add(v,2);add(v,1);}
 pin(0);
 for(let v=1;v<=n;v++){add(v,3);pin(v);add(0,6);}
 let parity=t.reduce((s,j)=>s+j.d,0)%2;
 for(let i=0;i<6+(parity);i++)pin(0);
 for(const c of clauses){
  for(const [v,p] of c){
   if(p){add(v,12);add(0,12);add(0,12);add(v,18);add(0,6);}
   else{add(0,12);add(v,12);add(0,6);add(v,9);add(0,15);}
  }
  add(0,3);add(0,9);
 }
 return t;
}
function play(t,A){
 let h=1,l=7,z=0;
 for(const {d,v} of t.slice(1)){
  const y=v?3*A[v-1]:0,g=d+y-z;
  if(g<=0||Math.abs(y-z)>3||g>21)throw Error("gap");
  l+=2*g;z=y;if(mod(l)===0)throw Error("wheel");
  h=Math.abs(h-g);if(h>21)throw Error("cap");
 }
 return h===1;
}
let comparisons=0,solvable=0;
const pool=Array.from({length:8},(_,k)=>Array.from({length:3},(_,i)=>[i+1,Boolean(k>>i&1)]));
for(let M=0;M<256;M++){
 const clauses=pool.filter((_,j)=>M>>j&1),t=make(3,clauses);
 let yes=false;
 for(let a=0;a<8;a++){
  const x=Array.from({length:3},(_,i)=>a>>i&1);
  const value=clauses.every(c=>c.some(([v,p])=>Boolean(x[v-1])===p));
  if(play(t,x)!==value)throw Error("SAT mismatch");
  comparisons++;yes||=value;
 }
 solvable+=yes;
}
console.log({comparisons,solvable});
```
