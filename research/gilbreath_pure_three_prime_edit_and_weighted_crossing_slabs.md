# A pure three-prime interaction and its weighted crossing ledger

Start with the atlas's [endpoint support lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/25335ad6e686e8896e65e25ee0e65be3b5c0fa47), [dyadic width blindness](https://github.com/eliottcassidy2000/abstract-structures/blob/5bf8f7ac9faf4323c5799351d42ffb412f6e592a/abstract-concepts/gilbreath-insertion-parity-does-not-certify-repair.md), and [Hadamard's two-edit fold charge](https://github.com/eliottcassidy2000/math/blob/c737877d1424e004940d9a08404ce266f7581402/research/hadamard_gilbreath_exact_two_edit_fold_charge_20261213.md).

## The eight-vertex prime edit cube

Start with the retained primes
```
3,5,7,11,19,31,37,41,43,59,73,79
```
and independently insert 13, 61 and 67. In all eight variants every prefix shelf genuinely collapses to a singleton by its own deadline (including shelves already singleton at tick zero), and every proper prefix has binary apex. At the endpoint 79, the seven proper subsets of insertions have apex **0**. Only the full set has apex **2**, with a nontrivial final merge at tick 5. All eight final parity bits are zero. Even before the last absolute fold, the signed cube in mask order is exactly `(0,0,0,0,0,0,0,2)`. The defect is an *inherited* third-order mixed charge there, not a fresh sign-crossing at the last fold. Knowing all single and pair responses at the apex leaves it completely undetected.

An exhaustive clean-prefix search through 97 gives the earliest pure three-edit examples at 79. There are exactly four list/edit-triple pairs at that first endpoint if all seven proper-subset apices must equal one binary value and the full list must have a positive-tick merge. Only the displayed pair also has zero mixed effect modulo two. There is no such pure interaction of order at least four through 97. These are finite assertions on subsequences, not on consecutive primes. The search prunes a prefix only if its shelf does not collapse or it already has nonbinary apex, since any later candidate requires every proper prefix to pass. When extending a set of marked deletions, test the new face completely; it must already be all one value for any larger all-proper-subset deck to qualify.

## Exact fresh charge by a weighted antichain

Independently of the prime restrictions, let an affine signed fold input be `z+sum_(i in S) a_i`. Reverse negative steps by reflecting their Boolean coordinates and translating z, keeping the resulting overall orientation sign. Zero steps give zero fresh charge. For positive steps, pick the two least, `m<=d`, and write `s_R` for the sum over a subset R of the remaining k-2 steps. The fresh interaction is exactly
```
2 Σ_R (-1)^(k-2-|R|) length([0,m] ∩ [-z-s_R-d,-z-s_R]).
```
Indeed `Δ_m Δ_d |u|` is the integral over [0,m] of the jump of the sign function across a shift d. In particular for an integration point x, the active subsets R lie in the open weighted slab `-z-x-d < s_R < -z-x`. Two different comparable subsets differ in weight by at least d, so this slice is an antichain. Its signed size is bounded by its cardinality, at most the middle binomial coefficient by the random maximal-chain (LYM) count. Integrating gives the sharp constant `2m binom(k-2,floor((k-2)/2))`. Equal steps and `z=-(1+floor((k-2)/2))m` leave exactly the middle rank active throughout the interior of integration. This is an independent weighted-slab derivation of the [fresh bound also obtained by Ramanujan](https://github.com/eliottcassidy2000/abstract-structures/commit/4d7979552960612a68113352e79608a20d7f7a9b); the overlap formula retains the signed cancellation and the actual width of each slice.

If the signed inputs are not affine, subtract the affine singleton part first. Each non-affine cube entry contributes the actual difference of two absolute values, bounded by the absolute value of its entrywise residual. With inherited Möbius terms `c_T`, the total error is bounded by `Σ_(|T|>=2) 2^(k-|T|)|c_T|`. Do not apply the fresh bound to an inherited charge: the displayed prime cube has every singleton step and every pair charge zero at the final fold. In particular the fresh bound is zero there while the transmitted third-order charge is 2.

## Replay

```js
const P=[];
for(let p=3;p<=97;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0)ok=false;if(ok)P.push(p)}
function ex(d,g){let a=g%2,b=g,v=g,e=[g],t=a===b?0:-1;
 for(const c of d){const A=c<a?a-c:c>b?c-b:(c-a)%2;b=Math.max(Math.abs(a-c),Math.abs(b-c));a=A;e.push(v=Math.abs(v-c));if(t<0&&a===b)t=e.length-1}
 return [e,t,v];
}
const maps=P.map(()=>new Map());let visits=0;
function dfs(j,l,d,mask){
 for(let k=j;k<P.length;k++){
  const [e,t,v]=ex(d,(P[k]-P[l])/2);visits++;if(t<0)continue;
  maps[k].set(mask,[t,v]);if(v<=1)dfs(k+1,k,e,mask|1<<(k-1));
 }
}
dfs(1,0,[],0);
const B={},found=[];
for(let e=1;e<P.length;e++)for(const [m,[t,v]] of maps[e]){
 if(v<=1||t===0)continue;
 const I=[];for(let i=0;i<e-1;i++)if(m>>i&1)I.push(i);
 const without=maps[e];
 for(let b of [0,1]){
  const cand=I.filter(i=>without.get(m^(1<<i))?.[1]===b);
  function test(j,D,Q){
   if(D.length>=3){
    if(!B[D.length])B[D.length]=P[e];
    if(B[D.length]===P[e])found.push([P[e],[3,...I.map(i=>P[i+1]),P[e]],D.map(i=>P[i+1]),b,t,v]);
   }
   for(let k=j;k<cand.length;k++){
    const f=1<<cand[k];
    if(Q.every(q=>without.get(m^q^f)?.[1]===b))test(k+1,[...D,cand[k]],[...Q,...Q.map(q=>q|f)]);
   }
  }
  test(0,[],[0]);
 }
}
const expected=[
 [79,[3,5,7,11,13,19,23,37,59,61,67,71,73,79],[13,67,71],1,2,4],
 [79,[3,5,7,11,13,19,31,37,41,43,59,61,67,73,79],[13,61,67],0,5,2],
 [79,[3,5,7,11,17,19,23,37,59,61,67,71,73,79],[17,67,71],1,2,4],
 [79,[3,5,7,11,17,19,31,37,43,61,67,71,73,79],[17,67,71],1,2,2]];
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));}
eq([visits,B,found],[302398,{"3":79},expected]);
const [,full,D]=found[1];
const charges=[];
for(let m=0;m<8;m++){
 const p=full.filter(q=>!D.includes(q)||(m>>D.indexOf(q)&1));
 let r=p.slice(1).map((q,i)=>(q-p[i])/2), z;
 while(r.length>1){
  if(r.length===2)z=r[1]-r[0];
  r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));
 }
 charges.push([z,r[0]]);
}
eq(charges,[[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[2,2]]);
```
