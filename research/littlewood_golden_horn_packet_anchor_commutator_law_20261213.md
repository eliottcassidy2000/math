# The six packets resolve both golden commutator branches

[Kaczynski's six-packet moment](https://github.com/eliottcassidy2000/math/commit/a28be70892c977f8eff719eefa7a591f6435bfd3) separates transitive quintic Galois groups. The same packets refine [the golden five-sheet lifts of Alexander's exterior](https://github.com/eliottcassidy2000/math/commit/6c27f07ef1598d787e385318fde1f218d682c717): they recover the branches of a commutator decomposition by a geometric marking, not by an average.

## A sign on triples, not on a single packet

Identify the six packets (Sylow five-subgroups of A5) with the six points of P¹(F5) using A5≅PSL₂(F5): each five-subgroup fixes a unique point, and each point stabilizer has a unique five-subgroup. Fix a coordinate and write v_x=(x,1), v_∞=(1,0). For distinct packets put
```
s(x,y,z) = χ(det(v_x,v_y) det(v_y,v_z) det(v_z,v_x)).
```
Here χ is the nonzero quadratic character. Choosing different representatives multiplies by a square. The sign is symmetric because −1 is a square. A projectivity changes all triple signs by χ(det). Every four packets have triple-sign product +1 because each edge occurs twice. Indeed the group of all sign-preserving permutations is exactly PSL₂(F5): PGL₂(F5) is sharply three-transitive; after fixing ∞,0,1 an extra sign-preserving permutation cannot move 2,3,4, which have distinct pairs (χ(x),χ(x−1)). The sign-swappers form the other PGL coset.

An order-five element g with fixed packet x is conjugate over the packet line to translation y↦y+t with x=∞. Therefore s(x,y,gy)=χ(t), independent of the other packet y. With the choice of icosahedral representation assigning the square translation to trace φ, this sign gives trace (1+s√5)/2. Odd sheet renaming swaps the calibration. This is a concrete read of the two traces which a fixed-packet count alone cannot distinguish.

## Exact same-class commutator law in packet coordinates

Write f(h) for the unique fixed packet of an order-five element h. Fix g of order five, and choose any mark y≠f(g). For each k=1,2, there is **exactly one ordered pair** (a,b) of 5-cycles of the A5 class of g with
```
[a,b]=g;   f(a)=y;   f(b)=g^(−k)y.
```
There are no others. In particular the two centralizer orbits from the earlier replay are exactly steps −1 and −2 of the parent action, not two arbitrary banks.

Proof: use a projectivity to make g=T:x↦x+1 and y=0. A sign-swapping change is allowed because it swaps all three classes together. Then an a of the same class fixing 0 is L(k)=[[1,0],[k,1]], k=±1: conjugating by x↦−1/x reads translation −k. Write B for the b-matrix, with finite fixed point z, as T_z L(l) T_(-z), l=±1. The case b fixes ∞ is not omitted: then B=T_l, and since B commutes with T, the commutator equation [A,B]=T would imply A B A⁻¹=T B. The right side is either identity (impossible) or another nontrivial translation fixing ∞, while the left fixes A∞≠∞.

For finite z, use determinant-one lifts and write AB=±TBA. With the plus sign the bottom-left equality forces 2klz=0, hence z=0, and the top-right equality then gives 0=1. With the minus sign the bottom-left equality forces l=−k, and the top-right forces l(2z²+z)=1. The values of 2z²+z on 0,...,4 are (0,3,0,1,1). Thus l=1, k=−1 and z=−1 or −2. Substitution gives every other entry equality (the remaining quadratic is (z+1)(z+2)=0). This proves existence, uniqueness and exhaustiveness. The left child depends only on y; the right child is fixed by the selected step.

Each child can now use the **parent's fixed packet as its own mark**, since both child fixed packets differ from that of the parent. One initial extra mark and a binary branch choice at each internal node propagate indefinitely through Hatcher's commutator tree, preserving the signed golden trace. No unmarked conjugation-equivariant choice exists: the parent's centralizer moves the five choices of y freely. This is a packet-level construction of the five-sheet exterior covers, not a claim that a solvable quintic provides exterior monodromy or that a prime-average result proves a conjecture.

## Finite check

```js
const result=(()=>{

const mod=x=>(x%5+5)%5, eps=x=>[1,4].includes(mod(x))?1:-1;
const colors=[0,1,2,3,4,5], rep=x=>x===5?[1,0]:[x,1], dt=(x,y)=>x[0]*y[1]-x[1]*y[0], sign=(x,y,z)=>eps(dt(rep(x),rep(y))*dt(rep(y),rep(z))*dt(rep(z),rep(x)));
const iv=x=>[0,1,3,2,4][mod(x)];
const U=[];for(let n=0;n<625;n++){const [a,b,c,d]=[n%5,Math.floor(n/5)%5,Math.floor(n/25)%5,Math.floor(n/125)];let L=[a,b,c,d],det=mod(a*d-b*c);if(!det||L.find(x=>x)!==1)continue;const p=colors.map(x=>{const [u,v]=rep(x),X=mod(a*u+b*v),Y=mod(c*u+d*v);return Y?mod(X*iv(Y)):5;});U.push({p,det:eps(det)});}
const key=a=>a.join(""),mul=(a,b)=>b.map(i=>a[i]),inv=a=>a.map((_,i)=>a.indexOf(i)),comm=(a,b)=>mul(mul(mul(a,b),inv(a)),inv(b));
const fx=p=>colors.filter(i=>p[i]===i), col=p=>{let f=fx(p);if(f.length!==1)return 0;let y=colors.find(i=>i!==f[0]);if(p[y]===y)return 0;return sign(f[0],y,p[y]);};
const result={};
for(const t of [1,2]){const g=colors.map(x=>x===5?x:mod(x+t));let v=[];for(const {p:a,det:A} of U)for(const {p:b,det:B} of U)if(A===1&&B===1&&col(a)===col(g)&&col(b)===col(g)&&key(comm(a,b))===key(g)){v.push({anchors:[fx(a)[0],fx(b)[0]],step:mod(fx(b)[0]-fx(a)[0]),a:key(a),b:key(b)});}result[t]=v;}
return result;

})();
for (const t of [1,2]) {
  const rows=result[t];
  for(let y=0;y<5;y++) {
    const found=rows.filter(r=>r.anchors[0]===y).map(r=>r.step).sort();
    const want=[(5-t)%5,(10-2*t)%5].sort();
    if(JSON.stringify(found)!==JSON.stringify(want))throw Error("missing or duplicate marked step");
  }
}
console.log("Both projective golden signs have exactly the two claimed marked branches.");
```
