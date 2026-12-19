# Pythagorean rotations on Pollock's solid sheets: exact jumps and a sharp prime-height cost

The archived [Pythagorean hinge](../05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) and [orthogonal prime moves](../05-knowledge/results/orthogonal_prime_moves_pollock_moore_20261208.md) preserve a square-shell sum when the four summands come in opposite pairs. The [FCC quartet](https://github.com/eliottcassidy2000/math/blob/47991ab868b535d08156dc3bdf81390ca7f06b13/research/littlewood-pollock-fcc-quartet-two-local-gates.md) keeps another term: the cubic product of the three deviations. The same rotation now makes a controlled nonzero jump. The rhombic dodecahedron and truncated octahedron give different exact jump sets, using their FCC and doubled BCC center lattices respectively, as in the [octahedral paired-shell analysis](./pollock-octahedral-solid-parity-exact-paired-shells.md).

## Rotation domain and exact range

Use T(t)=(t^3−t)/6 and fix a center A. Take the four indices A+x+y+z, A+x−y−z, A−x+y−z, A−x−y+z and an unchanged fifth index if desired. Their tetrahedral total is 4T(A)+2A(x²+y²+z²)+4xyz. Both the first and second index moments are fixed by rotating (x,y).

Let m>n>0 be coprime of opposite parity, and set (a,b,c)=(m²−n²,2mn,m²+n²). Rotate x+iy by (a+ib)/c=(m+in)/(m−in), leaving z unchanged. The rotation is integral exactly on the sublattice
`(x,y)=(mu+nv,−nu+mv)`, with transformed coordinates `(mu−nv,nu+mv)`.
Indeed m±in are coprime in the Gaussian integers: a common divisor divides 2m and 2in, hence divides 2, but the norms are odd. The horizontal domain has index c. Substituting gives
`ΔT = 4b · z(u²−v²)`.
The same calculation for any cubic f with leading coefficient L gives Δf=24Lb·z(u²−v²). This yields, for instance, four times the tetrahedral jump in the octahedral quartet, distinct from the six-summand paired shell in which the product term cancels.

Writing D=ΔT/(4b), the exact possible increments, with no fixed cap on A, are:

| Lattice of deviations | Possible D |
| --- | --- |
| Cubic, Z³ | every integer |
| FCC, x+y+z even | odd integers and multiples of 8 |
| Doubled BCC, x=y=z mod 2 | multiples of 8 |

The original and transformed vectors have the same coordinate parities. The parities of (x,y) are those of (u,v), possibly swapped. For FCC, if z is odd the other two parities differ and D is odd; every odd value is realized with z=1 and consecutive u,v. If z is even then u,v have the same parity so their square difference is a multiple of 4; u=2,v=0,z=D/4 realizes every multiple of 8. On BCC's even sheet use the same witness. On its odd sheet odd squares agree modulo 8 and (2k+1)^2−(2k−1)^2=8k, so that sheet alone also attains every multiple of 8. Over Z³ take u=1,v=0,z=D. Increasing A makes all four indices at each endpoint at least 2, so these are genuine positive tetrahedrals. These are sets of differences, not prescribed absolute totals.

## Sharp prime-step height fence on FCC

For every odd prime P≥5, the smallest common center A for a jump of +16P between positive FCC quartets by a **single** such coordinate-plane primitive rotation is exactly **P+5**, even allowing the Pythagorean triple to vary. Thus the smallest center for these jumps grows linearly in the prime jump parameter, not its cube root.

Proof: b is a multiple of 4 and b/4 divides P. When b=4, the parameters are (2,1). If |z|=P then |u²−v²|=1 and (u,v) is a signed coordinate unit. Across the two quartets the least offset is −P−3: each endpoint has a different sign of xy, so one has the pair with offset −|z|−(2+1). If |z|=1, the two absolute parameter coordinates are (P+1)/2 and (P−1)/2. Across the initial and final vectors the largest absolute horizontal coordinate is (3P+1)/2. Each horizontal coordinate in either vector must have absolute value at most A−2, by averaging the corresponding pair of indices with the same sign on that coordinate. This requires A≥P+5 for P≥5.

When b=4P, the parameter choices are (2P,1) and (P,2). Now |z|=1 and (u,v) is again a signed coordinate unit. The sign flip of xy across the two quartets makes the least offset −1−(m+n), requiring A≥m+n+3≥P+5. Coordinate permutations or reversing the rotation do not change this lower bound. Equality is realized by (m,n)=(2,1), (u,v,z)=(1,0,P). At P=5 the four centered indices move from (16,8,2,14) to (18,6,4,12) and the tetrahedral sum moves from 1220 to 1300. In contrast the same jump is impossible on the BCC sheet at every height, since every BCC jump by any primitive rotation is a multiple of 128.

This narrows one proof route for [Pollock's five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral): a single Pythagorean plane rotation cannot cheaply repair an arbitrary signed deficit. It does not constrain general five-term representations or trades that change the center, singleton or norm shell. The next useful test is whether several cheaper moves actually compose through the same positive shell, rather than just adding their allowed differences.

## Replay

The following JavaScript checks 287,091 rotation inputs and the first 23 prime centers:
```js
function replay(){
const T=t=>t*(t*t-1)/6;
const form=(A,x,y,z)=>[A+x+y+z,A+x-y-z,A-x+y-z,A-x-y+z];
const sum=a=>a.reduce((s,x)=>s+T(x),0);
const gcd=(x,y)=>y?gcd(y,x%y):x;
const check=(v,msg)=>{if(!v)throw Error(msg)};
let count=0;
for(let m=2;m<=12;m++)for(let n=1;n<m;n++)if((m+n)%2&&gcd(m,n)===1)
for(let u=-10;u<=10;u++)for(let v=-10;v<=10;v++)for(let z=-10;z<=10;z++){
 const x=m*u+n*v,y=-n*u+m*v,X=m*u-n*v,Y=n*u+m*v;
 const A=2+Math.max(Math.abs(x)+Math.abs(y),Math.abs(X)+Math.abs(Y))+Math.abs(z);
 const D=z*(u*u-v*v);
 check(sum(form(A,X,Y,z))-sum(form(A,x,y,z))===8*m*n*D,"trade");
 if((x+y+z)%2===0)check(D%2!==0||D%8===0,"FCC");
 if((x-y)%2===0&&(x-z)%2===0)check(D%8===0,"BCC");
 count++;
}
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 let min=Infinity;
 for(const [m,n] of [[2,1],[2*p,1],[p,2]])for(let u=-p;u<=p;u++)for(let v=-p;v<=p;v++){
  const den=m*n*(u*u-v*v);
  if(!den||2*p%den)continue;
  const z=2*p/den;
  if((u+v+z)%2)continue;
  const offsets=[...form(0,m*u+n*v,-n*u+m*v,z),...form(0,m*u-n*v,n*u+m*v,z)];
  min=Math.min(min,2-Math.min(...offsets));
 }
 check(min===p+5,"first center "+p);
}
return count;
}
console.log(replay());
```
