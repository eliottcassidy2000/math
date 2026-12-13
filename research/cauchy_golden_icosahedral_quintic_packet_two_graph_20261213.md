# The six quintic packets are the golden icosahedral two-graph

This makes the golden ratio in the five-label comparison literal. The six quintic packet states in the [projective triple dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0) are the six points of P¹(F₅), with triple color the quadratic character of the product of the three cyclic pairwise determinants. Their two colors have a Euclidean realization as the two Gram volumes of triples of **antipodal axes of the regular icosahedron**.

Let φ=(1+√5)/2 and choose one vector from each of the six icosahedral axes:
```
v0=(0,1,φ), v1=(0,1,−φ), v2=(1,φ,0),
v3=(1,−φ,0), v4=(φ,0,1), v5=(φ,0,−1).
```
Normalize by the common length. Each off-diagonal inner product is ±1/√5, since the unnormalized dots are ±φ and φ/(1+φ²)=1/√5. For three axes the sign of the product of the three inner products does not depend on the chosen signs of the axis representatives. Identify the projective points ∞,0,1,2,3,4 with axes 0,1,4,2,3,5, respectively. The twenty triple signs agree exactly with the projective determinant signs (explicit check below). The two squared volumes of the unit parallelepipeds are
```
det Gram(v_i,v_j,v_k) = (2/5)(1 ± 1/√5),
```
where the formula uses normalized vectors and the sign is the triple color. The formula follows by expanding the determinant with diagonal 1 and off-diagonal squares 1/5.

**Golden conjugation exchanges the colors.** The 6×6 normalized Gram matrix G has entries in Q(√5), and σ:√5↦−√5 sends it to 2I−G. The six unit vectors are a tight frame: summing their outer products gives 2I₃ by inspection. Hence G/2 is the rank-three orthogonal projector onto their row space, and σ(G)/2 is the projector onto its orthogonal complement. The sign flip is thus a concrete exchange of the two complementary three-planes in R⁶, not merely a relabeling of the same real Gram geometry. Each of the two Gram volumes is the quadratic conjugate of the other.

**Quintic and horned-sphere scope.** On the packet set, square-determinant projective maps preserve the color and nonsquare ones reverse it. The geometric sign group therefore realizes the same A₅/S₅ distinction as the projective packet action, not an obstruction for every quintic. In the [special solvable golden quintic](https://github.com/eliottcassidy2000/math/commit/69fa13d48790a5aab607075e98043ef0e118b217), the quadratic sign field is exactly Q(√5): the root-address multiplier has even permutation sign exactly when it is a square, and the same character acts on √5. Thus passing to the golden field fixes which volume class is called positive, without making the full affine action trivial. The horned exterior's A₅ action can still change packets within the preserved two-graph; it does not factor into the solvable golden affine group. No step here claims a radical solution to a generic quintic or a new Chan–Pak transfer.

## Exact sign replay

Use integer pairs [a,b] for a+bφ and φ²=1+φ. All twenty triple signs are then checked without floating-point comparisons.
```js
const v=[[[0,0],[1,0],[0,1]],[[0,0],[1,0],[0,-1]],
 [[1,0],[0,1],[0,0]],[[1,0],[0,-1],[0,0]],
 [[0,1],[0,0],[1,0]],[[0,1],[0,0],[-1,0]]];
const mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const dot=(u,v)=>u.map((a,i)=>mul(a,v[i])).reduce(([a,b],[c,d])=>[a+c,b+d],[0,0]);
const sign=(i,j)=>{const [a,b]=dot(v[i],v[j]);if(a||Math.abs(b)!==1)throw Error("axis");return b;};
const p=[[1,0],[0,1],[1,1],[2,1],[3,1],[4,1]], w=[0,1,4,2,3,5];
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
 const q=((det(p[i],p[j])*det(p[j],p[k])*det(p[k],p[i]))%5+5)%5;
 if(!q||sign(w[i],w[j])*sign(w[j],w[k])*sign(w[k],w[i])!==([1,4].includes(q)?1:-1))throw Error("triple");
}
```
