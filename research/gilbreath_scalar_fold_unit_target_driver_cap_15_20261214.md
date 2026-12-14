# Driver cap fifteen for the genuine scalar SAT machine

The [three-state scalar-fold SAT reduction](gilbreath_scalar_fold_unit_target_constant_driver_sat_20261214.md) needs no driver greater than **15**, either before or after edits. Keep the old negative literal (4,4+b,2−b,3+b,5−b) in normalized units, and replace the positive literal by

    (4,4+b,4−b,4+b,4−b,4).

This new word has only two positive bit excursions. For b=0 it consists of six applications of h↦|h−4|, hence is the identity on {0,2,4}. For b=1 its outputs at h=0,2,4 are 4,2,4 respectively, as required. Every entry in both words is at most 5; multiplying by the shared wheel 3 gives cap 15. All guards and reset drivers have cap at most 9, and the seed is fixed at 1. The proof of exact equivalence to 3-SAT, the branch-strictness of the clause machine, and the limitation to synthetic scalar drivers remain unchanged.

The two literal words were found by breadth-first search on pairs of transition maps of the three marked states. For this specific state encoding and allowed operations (positive bit excursions and constant drivers), normalized cap 4 did not realize either desired transition, with 291 reachable map pairs from the identity. This finite observation is not a lower bound on other encodings. Literal evaluation and the full 2,048 assignment/formula replay at cap 15 follow.

```js
const F=(h,...d)=>d.reduce((h,v)=>Math.abs(h-v),h),mod=x=>(x%3+3)%3;
function literal(x,pos){return pos?[4,4+x,4-x,4+x,4-x,4]:[4,4+x,2-x,3+x,5-x];}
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
   if(p){add(0,12);add(v,12);add(0,12);add(v,12);add(0,12);add(0,12);}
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
  if(g<=0||Math.abs(y-z)>3||g>15)throw Error("gap");
  l+=2*g;z=y;if(mod(l)===0)throw Error("wheel");
  h=Math.abs(h-g);if(h>15)throw Error("cap");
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
