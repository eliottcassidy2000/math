# Kleene fixed points, integer tensor marks, and one endpoint orbit at p=31

For sixteen runners with fifteen positive speeds prime to 31, suppose the ratio R of largest to smallest speed is at most (17/15)². There is exactly **one signed-residue orbit** in which every one of the thirty [paired endpoint probes](https://github.com/eliottcassidy2000/math/blob/d9eee02799ec60c08b9f04cc7feada75dc22d3d0/research/lonely-runner-p31-signed-endpoint-cycle-gates.md) can fail. Its sharp infimum speed ratio is 17/15, not attained. Below or at that infimum the probes suffice. In the remaining interval the obstruction is only failure of this probe bank, not a counterexample to Lonely Runner. This refines the sign/ratio obstruction and is compatible with the [unrestricted endpoint-bank failure](https://github.com/eliottcassidy2000/math/blob/228edea978456fa8ed110cb27a801591b018ea14/research/littlewood-lonely-runner-p31-two-sided-endpoint-bank-sharp-failure-37.md).

## Turn two recursive checks into one exact arithmetic contraction

If the signed classes modulo ±1 are not all present, an a/31 time is already lonely. Otherwise keep one orientation per folded class and normalize the chosen representative of class 1 to +1 by global negation. Let S be the resulting set of fifteen signed residues, and x_i the speed of the runner with mark i in S.

At the forward endpoint of i the only possible blockers in this ratio range have residues −2 and −3 relative to i. If −2i lies in S, it always blocks, since its lower ratio threshold 1/15 is automatic. Otherwise −3i must be in S and it blocks iff x_(−3i)>(17/15)x_i. At the backward endpoint +2,+3,+4 are automatic blockers when present, and otherwise only +5 can block, with threshold 49/47. To verify exactness, in the forward direction a negative mark −r blocks iff 16r−31<15(x_j/x_i)<16r+31 for the stated band. Positive forward and negative backward overflows would require ratio at least 225/47. For the remaining positive backward marks use 16r−31<47(x_j/x_i)<16r+31. All relevant upper limits exceed (17/15)², and the excluded next lower thresholds are 33/15 and 65/47.

For each fixed orientation retain the forced arcs labeled F or B, of weights 17/15 and 49/47. An absent required residue rules out the orientation. A directed cycle rules it out too, since all factors are strictly greater than one. On a directed acyclic graph the supremum of the required ratios is the largest product along a path; the inequality on R is strict if there is any positive-length path attaining that product. Necessity is multiplication along the path. For sufficiency, slightly inflate each arc factor and assign each vertex the maximum of the incoming path products and 1. Choose inflation small enough that the maximum stays below R. Strict inequalities persist on a neighborhood of this real vector, and scaling then rounding each coordinate into its named residue class modulo 31 gives integer speeds there, with strict ratio bound.

There is also a literal exact integral contraction: put formal monomial X on each F arc and Y on each B arc, adding entries for parallel arcs. The (i,j) entry of the r-fold matrix product over Z[X,Y] counts marked paths; a monomial X^a Y^b represents ratio (17/15)^a(49/47)^b. No sign cancellation can erase a path. The contracted index is the same named intermediate runner on both sides, not merely one runner of the same rank or a fresh copy of its orientation. An orientation with any length-15 path is cyclic; otherwise lengths through 14 suffice. This is a finite integer tensor-network calculation. The [arithmetic tensor geometry preprint](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) uses a shared index at multiple sites as an actual resource and treats simultaneous real and place-adic errors. That is the reason to keep the copy index explicit here. Its approximation theorem is not needed or claimed to apply to these exact contractions.

## Where Kleene's recursion theorem does and does not help

The cutoff of 15 comes from the finite marked carrier, not from program self-reference. [Kleene's recursion theorem](https://doi.org/10.2307/2267778) gives a program access to its own index in its behavior. It cannot supply a universal sound stopping bound even for integer tensor stages with only one possible rank increase. For an index e define the stage-t matrix diag(1,b_e(t)), where b_e(t) says whether program e has halted on input 0 by step t. Every such rank sequence is monotone and eventually constant. If a total algorithm B(e) bounded the first stable stage for all these sequences, choose via the recursion theorem a program that computes B on its own index, waits more than B(e) steps, and then halts. Its rank changes strictly after the alleged bound. Thus a recursive compiler can name and run its own proposed check, but it must separately exhibit a finite carrier, a well-founded decrease, or an equivalent certificate. The named path carrier given above supplies such a certificate for this probe bank only.

## Orbit census

Of 2^14 sign charts, 16,353 lack a required residue, one has a forced cycle, and 15 more force a product at least (17/15)². The other 15 are exactly the normalized multiplicative translates of

    1,29,28,27,5,6,24,8,22,21,20,19,13,14,15.

In this orbit the maximum forced product is 17/15. The representative, with low speeds on the sources of forced arcs and high speeds elsewhere, is realized for example by (3101,3129,3717,3716,3694,3695,3124,3697,3122,3710,3709,3708,3702,3114,3704). Direct substitution blocks both endpoints for every runner. Neither the orbit computation nor the tensor argument asserts that these speeds lack a lonely time.

```js
const Rn=289n,Rd=225n,seen=[],counts={missing:0,cycle:0,long:0,keep:0};
const mod=z=>(z%31+31)%31;
for(let mask=0;mask<1<<14;mask++){
 const V=[1,...Array.from({length:14},(_,i)=>(mask>>i&1)?29-i:i+2)];
 const S=new Set(V), E=new Map(V.map(x=>[x,[]]));
 let ok=true;
 for(const x of V){
  if(!S.has(mod(-2*x))){
   if(!S.has(mod(-3*x))){ok=false;break;}
   E.get(x).push([mod(-3*x),17n,15n]);
  }
  if(![2,3,4].some(y=>S.has(mod(y*x)))){
   if(!S.has(mod(5*x))){ok=false;break;}
   E.get(x).push([mod(5*x),49n,47n]);
  }
 }
 if(!ok){counts.missing++;continue;}
 const state=new Map(),D=new Map();
 function go(x){
  if(state.get(x)===1)return null;
  if(state.get(x)===2)return D.get(x);
  state.set(x,1);let best=[1n,1n];
  for(const [y,a,b] of E.get(x)){
   const next=go(y);if(!next)return null;
   const [c,d]=next;if(a*c*best[1]>b*d*best[0])best=[a*c,b*d];
  }
  state.set(x,2);D.set(x,best);return best;
 }
 if(V.some(x=>!go(x))){counts.cycle++;continue;}
 if(V.some(x=>{const [a,b]=D.get(x);return a*Rd>=b*Rn;})){counts.long++;continue;}
 counts.keep++;seen.push({V,E:[...E].map(([x,e])=>[x,e.map(([y,a,b])=>[y,Number(a),Number(b)])]),D:[...D].map(([x,[a,b]])=>[x,[Number(a),Number(b)]])});
}
if(JSON.stringify(counts)!=='{"missing":16353,"cycle":1,"long":15,"keep":15}')throw Error("census");
const sig=V=>V.slice().sort((a,b)=>a-b).join();
const orbit=new Set(Array.from({length:30},(_,i)=>seen[0].V.map(x=>mod((i+1)*x))).filter(V=>V.includes(1)).map(sig));
if(orbit.size!==15||seen.some(o=>!orbit.has(sig(o.V))||
   o.D.some(([x,[a,b]])=>15*a>17*b)||
   !o.D.some(([x,[a,b]])=>15*a===17*b)))throw Error("orbit or threshold");
```
