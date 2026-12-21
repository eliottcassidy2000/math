# The halted order-five clock already forces quotients at depth eleven

At the one remaining small halted case (rotation order p=5, depth L=11), the least finite marked model has order **1110**, attained with Eisenstein ideal (7+3ζ) or its reflected choice (7+4ζ). The key is that every depth-eleven model on that halted branch is a quotient of the branch itself, although this is false on the nonhalting branch. This fills the case left below the nonhalting forced-quotient threshold in [Hadamard's size calculation](https://github.com/eliottcassidy2000/math/blob/bc8d30bd47773ffbf6181c80af0c128756bf21c1/research/hadamard-triangular-halting-branch-exact-finite-model-order.md#complete-small-prime-bridge-from-the-presentation-threshold).

## Two directions around the clock force commutation

Use a_i=b^i a b^(-i) for i mod 6 and put z_i=a_i^((-1)^i). Each z_i translates the dihedral rail by +1, and on the triangular rail z_(i+3) is the negative of z_i. The even triple z_0,z_2,z_4 sums to zero on the triangular rail; so does the odd triple. Any product of five z_i with triangular sum zero and factors in increasing cyclic order is a true halted identity at cost at most 11: traverse six b-steps to read the factors. The same is true in decreasing cyclic order, by using the opposite traversal. Repeating one height costs its multiplicity in a-letters and no extra b-steps. These are word identities, not an assumption that the target model is abelian.

The adjacent a_i commute from the length-eight commutator, hence so do adjacent z_i. The two traversals of the even triple plus the antipodal pair at 1 and 4 yield
```
z_0 z_1 z_2 z_4² = 1,
z_4² z_2 z_1 z_0 = 1.
```
Move the first factor in the second identity to the end, cancel the common final z_4², and use adjacent commutation with z_1. This forces z_0 and z_2 to commute. Conjugation by b (possibly inverting the individual z_i) gives all distance-two commutations.

The ordinary nonhalting four-mark relation a_i a_(i+1) a_(i+3)^(-1) a_(i+4)^(-1)=1 occurs by a six-b traversal and already holds at depth ten. By adjacent commutation this gives a_i a_(i+1)=a_(i+3)a_(i+4). The left side commutes with a_i, and a_(i+4) also commutes with a_i by distance two. Thus the remaining opposite pair a_i,a_(i+3) commutes, proving that the entire translation subgroup in every matching model is abelian.

Now take the two even/odd triples with the **same** cancelling pair at 0 and 3. Both give length-eleven identities with dihedral displacement +5. Their quotient in the abelian translation module has signed count +1 at all six heights. Together with the four-mark relations this generates the full nonhalting translation kernel, by the [rank staircase](nemenyi-triangular-clock-shortest-marked-presentation-depth-twelve.md): the all-ones count has common pair sum 2 and generates the missing rank-one quotient. Either length-eleven identity then imposes the pure dihedral translation of order dividing 5. The allowed model has order exactly 5 on that rail, because killing the generator would fail an earlier nonidentity test. In particular there is an epimorphism from the halted group onto every marked model.

## Quotient check

The actual quotient splits by the [coprime-center argument](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md). Neither rotation can disappear at depth 11: the dihedral rail was just treated, and collapsing the triangular rotation would kill the pure triangular nonidentity [b,u], where u=a b a b^(-1) is translation by 1+ζ and [b,u] has length at most ten. In a generated model every possible size is then 30 times the Eisenstein ideal norm. If the least hex norm h of the ideal exceeds 12, replacing it by a balanced ideal of hex norm 12 preserves every word test at depth 11 and reduces the order. So enumerate 1≤h≤12 and 0≤y≤h for z=h+yζ. Compare simultaneous shifts, not independent rail tests.

Exact replay:
```js
const L=11,p=5,ring=[[1,0],[0,1],[-1,-1]],q=[[0,0,0,0,0]];
const seen=new Set(["0,0,0,0"]), kill=[];
for(let i=0;i<q.length;i++){
 const [d,x,y,k,r]=q[i];
 if(k===0&&(d||x||y))kill.push([d,x,y]);
 if(r===L)continue;
 for(const s of [-1,1]){
  const adj=[[d,x,y,(k+s+6)%6],[
   ((d+s*(k%2?-1:1))%p+p)%p,
   x+s*ring[k%3][0],y+s*ring[k%3][1],k
  ]];
  for(const v of adj)if(!seen.has(v.join())){
   seen.add(v.join());q.push([...v,r+1]);
  }
 }
}
let best=Infinity,ties=[];
for(let h=1;h<=L+1;h++)for(let u=0;u<=h;u++){
 const n=h*h-h*u+u*u;
 if(30*n>best)continue;
 if(kill.some(([d,x,y])=>d===0&&(x*(h-u)+y*u)%n===0&&(y*h-x*u)%n===0))continue;
 if(30*n<best){best=30*n;ties=[];}
 ties.push([h,u]);
}
if(seen.size!==5736||kill.length!==804||best!==1110||String(ties)!=="7,3,7,4")
 throw Error("depth-eleven census");
```
The divisibility test is direct division using the conjugate of h+uζ. Only phase-zero nonidentity states can die in a quotient retaining both phase marks. This is finite local approximation at one depth, not an explicit finite-group halting compiler.
