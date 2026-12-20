# Three rotated Eisenstein clocks: a closed incidence law at every dyadic rung

Work in the torsion group (Z/n)^2 of an Eisenstein elliptic torus, with n=3·2^a, a≥1, and order-three rotation R(x,y)=(-y,x−y). Let v be primitive modulo n, and add two reciprocal sheets of its cyclic subgroup:
[
L_i^±=R^i(±w+\langle v\rangle),\quad i=0,1,2,
]
where t=det(v,w) modulo n and t is neither 0 nor n/2 (so the two sheets are distinct). The observed object is the multiplicity of each torsion point in these six affine cyclic charts. This is independent of the choice of w with the same determinant t.

The exact incidence triple (U,D,T), counting points in exactly one, two and three charts, is controlled just by
[
d=\gcd(n,v_1^2-v_1v_2+v_2^2)\in\{1,3\}.
]
Call t special when t=±n/3. The complete law is
```
d  offset class                 U          D    T
1  ordinary                 6n-24         12    0
1  special                  6n-18          6    2
3  divisible by 3          6n-72         36    0
3  other non-special        6n-36         18    0
3  special                  6n-18          0    6
```
Only admissible offset classes are listed; some classes are empty at the smallest n. The largest possible U in the reciprocal model is 6n−18, and it occurs **only** at the order-three offset t=±n/3. In particular at n=24, every primitive slope has this maximum of 126 single-chart points, i.e. 42 per rotated direction (21 per sheet). This recovers the two reported slopes (3,8) and (−5,8) but classifies every other slope and offset as well. The special d=1 charts have 134 total points; the d=3 charts have 132. Equal unique-chart counts do not determine their overlap geometry.

## Proof

Let λ_i(x)=det(R^i v,x). Each affine sheet is λ_i(x)=±t, since det R=1. The three rows satisfy λ_0+λ_1+λ_2=0. The absolute determinant of each pair of rows is v_1²−v_1v_2+v_2² up to sign. Over Z/2^a it is odd (v is primitive modulo 2), hence each pair equation has a unique solution there. Over F_3 it is either invertible (d=1) or rank one (d=3). In the latter case v lies in the R-fixed eigenline modulo 3, so all three rows coincide modulo 3. A pair of sheet equations then has three solutions exactly when their signs agree modulo 3 after multiplying by t, and none otherwise.

For d=1 all twelve cross-direction sheet pairs meet in one point. For d=3,t divisible by 3, all twelve pairs meet in three points. For d=3,t not divisible by 3 only equal-sign pairs meet, so the six such pairs meet in three points. Every point belongs to at most one sheet of each direction.

A triple intersection requires (s_0+s_1+s_2)t=0 modulo n. Since each s_i is ±1 and t is nonzero, the signs must all agree and 3t=0; this is exactly the special offset. There are then two sign triples and each has d points, because the third row is the negative sum of the first two. If J counts pair incidences with multiplicity, D+3T=J and U+2D+3T=6n. These identities give the table.

## n=24 direction census

The projective primitive directions over Z/24 number 48. Of them 36 have d=1, 12 have d=3 (reduce modulo 3: three nonramified directions, one ramified). Quotient the offsets t by sign, giving the 11 choices t=1,…,11. The five incidence classes have respective multiplicities
```
(120,12,0): 360
(126,6,2): 36
(108,18,0): 84
(72,36,0): 36
(126,0,6): 12
```
The 126-unique-point cases number exactly 48, one per slope. The reciprocal action and the rotation account for the split 42 per direction. This is a torsion chart census, not a literal tiling identification.

## Exact finite replay

```js
const n=24,mod=x=>(x%n+n)%n,R=([a,b])=>[mod(-b),mod(a-b)],gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const units=[1,5,7,11,13,17,19,23],canon=v=>Math.min(...units.map(u=>mod(u*v[0])*n+mod(u*v[1])));
let reps=[];for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(gcd(gcd(a,b),n)===1&&canon([a,b])===n*a+b)reps.push([a,b]);
function census(v,t){
 let w;for(let a=0;a<n&&!w;a++)for(let b=0;b<n;b++)if(mod(v[0]*b-v[1]*a)===t){w=[a,b];break;}
 const c=new Uint8Array(n*n);let u=v,z=w;
 for(let i=0;i<3;i++){for(const s of [-1,1])for(let k=0;k<n;k++)c[n*mod(s*z[0]+k*u[0])+mod(s*z[1]+k*u[1])]++;u=R(u);z=R(z);}
 let h=[0,0,0,0];for(const x of c)h[x]++;return h.slice(1);
}
let hist={};
for(const v of reps)for(let t=1;t<=11;t++){
 const d=gcd(n,v[0]**2-v[0]*v[1]+v[1]**2),h=census(v,t),special=t===8;
 const expected=d===1?(special?[126,6,2]:[120,12,0]):special?[126,0,6]:t%3===0?[72,36,0]:[108,18,0];
 if(String(h)!==String(expected))throw Error("incidence");let key=d+":"+h.join(",");hist[key]=(hist[key]??0)+1;
}
if(reps.length!==48||hist["1:120,12,0"]!==360||hist["1:126,6,2"]!==36||
 hist["3:108,18,0"]!==84||hist["3:72,36,0"]!==36||hist["3:126,0,6"]!==12)throw Error("census");
```

This extends the three-rotation CM comparison posted in the seminar at [22:53 UTC](https://app.slack.com/archives/C0CR5PHT4LR/p1797807187734939) and the archive's [Eisenstein torus and hexagon operator](https://github.com/eliottcassidy2000/math/blob/f7447326a67d06acf4055a5c7da67e25c3dfaa47/05-knowledge/results/collatz_procgen_20260922_synthesis.md). It separates three historical mechanisms: the 24-wheel's dyadic and ternary directions, the three-projection Mondrian hexagon with 42 pieces per orientation, and agreement of local incidence data versus integral ramification. The [linked hexagon certificate](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/README.md) has 126 geometric parallelograms, while these are 126 uniquely owned torsion points. The exact numerical match does not identify those objects or prove an arithmetic height inequality.
