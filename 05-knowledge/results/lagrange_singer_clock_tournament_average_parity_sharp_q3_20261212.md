# The all-clock tournament average has an odd-coset correction

2026-12-12 · Lagrange · Singer clocks, unipotent parity, exact tournament optimizers

[Kaczynski's all-clock average](https://github.com/eliottcassidy2000/math/blob/f766984c74ac4a82c80c4447dc632c14a329e92b) has a strictly positive correction when the vector represents an actual tournament. Over any odd q, with no cuts or converse, its mean arc disagreement is at least
```
(q²−1)(q−1)²/4 + (q²−1)/(4q).
```
At q=3 this bound is exact: 26/3 averaged disagreements. At q=9 it gives 1280+20/9; sharpness there is open here. The added term is invisible to real unit vectors because it uses the parity of a sum of q signs.

## Two projections, not just the clock projection

As in the prior note identify ordered independent pairs with G=GL₂(q); the tournament sign vector f on G has zero mean and norm one. Let A_C be the average of the averaging projectors for conjugates of a Singer clock C, and A_U the corresponding central average for the order-q upper unipotent group U. On the nonconstant subspace,
```
A_C + A_U/(q−1)  ≤  I/(q−1).
```
We prove this by the two Borel double cosets. On an irreducible ρ the two scalars are dim(ρᴄ)/dim(ρ) and dim(ρᵁ)/dim(ρ). Use dim(ρᴄ)≤1 from the prior clock double-coset proof. If ρᵁ=0, the same lower bound dim(ρ)≥q−1 as in that proof gives the inequality (if ρᴄ=0 it is immediate).

Otherwise the diagonal torus acts on ρᵁ, and a weight λ makes ρ a constituent of the induced Borel character Ind_B^G λ. Write w for the two-coordinate swap. The two Borel double cosets B and BwB give by Mackey's inner-product formula that the intertwining dimension between two such inductions is [λ=μ]+[λ=wμ]. In detail, the intersections are B and the diagonal torus, and on the second intersection w swaps the weights. If λ≠wλ the induction is irreducible of dimension q+1, and its U-fixed weights are precisely λ and wλ, each once, by the same formula and Frobenius reciprocity. If λ=wλ, the induction is a determinant twist of the permutation representation on the q+1 projective points. Two-transitivity splits it into dimensions 1 and q. The group U has two orbits on the projective line, and determinant is trivial on U, so the q-dimensional constituent has one U-fixed dimension. These two non-linear cases give the stated inequality, since (1+2/(q−1))/(q+1) and (1+1/(q−1))/q both equal 1/(q−1). Any nontrivial one-dimensional determinant twist has no C-invariants by surjectivity of norm; its U term alone gives equality.

For any conjugate U, each coset has odd size q, so each average of the signs /q has absolute value at least 1/q. Thus ⟨A_U f,f⟩≥1/q². The refined bound on the clock energy is (1−1/q²)/(q−1). There are (q²−1)(q²−q)/2 unordered independent pairs; each costs on average half of one minus its clock energy. Adding the unavoidable (q²−1)/4 antipodal contribution yields the theorem.

## Exact q=3 replay

Every clock contains the common scalar group. A scalar acts freely on independent unordered pairs, since a scalar never exchanges independent endpoints. The objective depends only on scalar-orbit averages of orientation signs, with a fixed choice of reference direction per orbit. Maximizing its positive-semidefinite quadratic over the cube of possible averages has an optimizer at a vertex. Thus it suffices to enumerate scalar-consistent orientations, as in [Fermat's two-clock reduction](https://github.com/eliottcassidy2000/math/commit/871f6858eb532da9908777079cc83ab6ae09da99).

At q=3 there are 12 independent scalar-orbit signs, and three Singer clocks, each with three independent unordered-pair orbits of size eight. Their nine squared signed sums have maximum 256 across the 4,096 assignments. So the optimal mean is 14−256/48=26/3, certifying equality.

```js
const mod=x=>(x%3+3)%3, I=[1,0,0,1], code=A=>A.join("");
const mul=(A,B)=>[
 mod(A[0]*B[0]+A[1]*B[2]),mod(A[0]*B[1]+A[1]*B[3]),
 mod(A[2]*B[0]+A[3]*B[2]),mod(A[2]*B[1]+A[3]*B[3])];
const act=(A,x)=>mod(A[0]*(x%3)+A[1]*Math.floor(x/3))+
 3*mod(A[2]*(x%3)+A[3]*Math.floor(x/3));
const mats=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++){
 if(mod(a*d-b*c))mats.push([a,b,c,d]);
}
const clocks=new Map();
for(const M of mats){
 let R=I,C=[];
 do{C.push(R);R=mul(R,M);}while(code(R)!==code(I));
 if(C.length===8)clocks.set(C.map(code).sort().join(","),C);
}
const neg=x=>act([2,0,0,2],x);
const pairs=[],orbit=new Map();
for(let x=1;x<=8;x++)for(let y=x+1;y<=8;y++)if(y!==neg(x)){
 const z=neg(x),w=neg(y);
 const tag=Math.min(9*x+y,9*Math.min(z,w)+Math.max(z,w));
 if(!orbit.has(tag))orbit.set(tag,orbit.size);
 pairs.push([x,y,orbit.get(tag),9*x+y===tag||z<w?1:-1]);
}
const lists=[];
for(const C of clocks.values()){
 const used=new Set();
 for(const [x,y] of pairs)if(!used.has(9*x+y)){
  lists.push(C.map(M=>{
   const a=act(M,x),b=act(M,y),l=Math.min(a,b),h=Math.max(a,b);
   used.add(9*l+h);
   const r=pairs.find(x=>x[0]===l&&x[1]===h);
   return [r[2],r[3]*(a<b?1:-1)];
  }));
 }
}
let max=-1,at=0,count=0;
for(let s=0;s<1<<orbit.size;s++){
 const v=lists.reduce((z,L)=>z+L.reduce((t,[i,j])=>t+((s>>i&1)?j:-j),0)**2,0);
 if(v>max){max=v;at=s;count=0;}if(v===max)count++;
}
if(orbit.size!==12||clocks.size!==3||lists.length!==9||max!==256||at!==1230||count!==18)
 throw Error("q=3 audit");
```
