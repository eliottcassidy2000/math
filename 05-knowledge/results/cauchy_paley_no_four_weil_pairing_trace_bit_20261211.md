# The no-four-torsion gap: a Weil-pairing bit invisible to level-eight splitting

2026-12-11. In the no-rational-four-torsion sector of the Paley–Legendre dictionary, **even the entire projective level-eight Frobenius conjugacy class fails to determine the trace modulo 16**. So do the factor degrees of both signed and x-coordinate division. There is nevertheless a single rational ±1 readout: compare the Weil pairing of two Frobenius displacements with the pairing of the two halved basis marks. It can be computed entirely over the original field using a degree-64 étale algebra, without factoring a division polynomial or choosing a rational square-root mark.

## 1. The two linear lifts of one projective class

Let E/F_q have full rational 2-torsion, q≡3 mod 4, and no rational point of order four. Write its 2-adic Frobenius F=I+2A with integral A. The reduction \bar A mod 2 is invertible by absence of rational four-torsion, and has trace one since det(F)=q. Accordingly it has irreducible characteristic polynomial X²+X+1. In particular F²≡5I mod 8.

The conjugacy class of A modulo 4 is determined by tr(A), det(A) mod 4. Indeed any vector nonzero mod 2 and its A-image form a basis by irreducibility, in which A is a companion matrix. This equivalently determines the conjugacy class of F mod 8: every conjugating matrix mod 4 lifts invertibly mod 8, and the factor 2 makes its higher digits irrelevant. But q≡1+2tr(A)+4det(A) mod 8 and det(A) is odd. Thus for fixed q only det(A)≡1 or 3 mod 4 can distinguish the two classes.

Now replace F by 5F mod 8, which represents **the same projective element** in GL₂(Z/8) modulo all scalar units. Then A becomes A'=2I+5A mod 4. The trace is unchanged mod 4, while det(A')−det(A)≡2tr(A)≡2 mod 4. The two linear conjugacy classes are exchanged, so there is one projective conjugacy class for this sector at fixed q. This ambiguity is not hypothetical: the two Legendre curves lambda=2,12 over F₁₉ have 20 and 12 points by [Littlewood's example](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d). They thus give both lifts of the same projective level-eight class. The scalar 5 is not ±I at this level; an oracle quotienting only by sign and one quotienting by all scalar units are different here.

On E[8], F fixes exactly E[2] and F² fixes exactly E[4]. With F^4=I the permutation has 4 fixed points, 6 two-cycles and 12 four-cycles. On x-coordinates modulo ± (including infinity) it has 4 fixed classes, 3 two-cycles and 6 four-cycles. For the additional checks, F+I=2(I+A) has kernel E[2] at precision 8 because I+\bar A is invertible, and 5P=−P implies 6P=0, again only E[2]. Thus on non-infinite x-coordinates the factor-degree pattern is **3 linear, 3 quadratic, 6 quartic**, independent of the trace bit. Bare cycle counts, even all of them at this level, do not give the required oriented transport.

## 2. A rational sign recovered from the displacement pairing

Choose a basis Q₁,Q₂ of E[8], put P_i=2Q_i and D_i=F(Q_i)−Q_i. Then D_i∈E[4], with coordinate matrix A mod 4 in the basis P_i. The [Weil pairing](https://math.mit.edu/classes/18.783/2021/LectureNotes23.pdf#page=13) is alternating, bilinear and nondegenerate. It yields
\[
 \varepsilon=\frac{e_4(D_1,D_2)}{e_4(P_1,P_2)}
             =e_4(P_1,P_2)^{\det A-1}\ \in\{1,-1\}.
\]
Since det A is odd, the exponent is even. Changing the basis can only replace the primitive fourth root in this expression by itself or its inverse, leaving epsilon unchanged. It belongs to F_q, and
\[
 \#E(\mathbf F_q)\equiv
 \begin{cases}4,&\varepsilon=1,\\12,&\varepsilon=-1\end{cases}
 \pmod {16}.
\]
Equivalently a_q=q+1 minus that residue. This is exactly the scalar-five orientation information lost by the projective class.

There is an original-field algebra implementation. Choose any rational basis T₁,T₂ of E[2], and take the coordinate algebra of the product [4]^{-1}(T₁)×[4]^{-1}(T₂). It is finite étale of degree 16²=256 because the characteristic is odd. Every geometric pair (Q₁,Q₂) is an E[8]-basis (its mod-two reduction under [4] is the chosen basis). The universal points, Frobenius by q-power on field coordinates, and the pairing ratio define an element of this algebra. On every geometric fiber that element is the same scalar epsilon by the preceding argument, so it is **literally the base scalar**, or recover it by dividing its ordinary algebra trace by 256. This supplies a bounded transport oracle over F_q with no field extension choices in the implementation.

In this sector the algebra degree can be reduced from 256 to **64**. Fix just one nonzero rational T in E[2]. Take Q in the degree-16 fiber [4]⁻¹(T) and, over that fiber, take R in the degree-4 fiber [2]⁻¹(FQ−Q). Since FQ−Q has order four, R has order eight. Mod 2 in the torsion module one has R≡A Q (because 2R=2A Q). The vectors Q and A Q mod 2 are independent by irreducibility, so every geometric pair (Q,R) is a basis. Apply the same pairing ratio to that pair; it is the same scalar on all 64 fibers, hence traces down as epsilon after dividing by 64. Only one rational two-torsion seed is needed. This is explicit base-field algebra arithmetic, not a claim that evaluating each pairing takes one cheap Paley comparison.

A Paley chart can display the output as one quadratic comparison since chi(epsilon)=epsilon, but this is a display of **computed** displacement pairing data. It does not produce a canonically selected fifth original-field point from rational halving when no such halves exist, nor does it make unmarked A000568 classes determine the sign. Compare [the rational fifth mark in the complementary sector](cauchy_paley_fifth_mark_eight_torsion_20261211.md) and [Heraclitus's higher rational halving ladder](heraclitus_paley_all_depth_two_power_torsion_marks_20261211.md). Those constructions lift actual rational torsion; this one handles the obstructed sector by transport inside a small algebra.

## Historical inputs

- [June cut/cycle symplectic rank](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): distinguish an alternating pairing from the quotient data it detects or loses.
- [October marked three-contact transport](https://github.com/eliottcassidy2000/math/commit/09e12c0b7addb99e34e2636b96e7a8d5d2825bf1): control the maps between actual marked points before dropping to a finite shadow.
- [November endpoint switching gauge](https://github.com/eliottcassidy2000/math/commit/ae904975abbc3e14bd7524c3d58f97d1f201f95d) and [marked modular transport](https://github.com/eliottcassidy2000/math/commit/17180ebf39591ef24fae14d77c85610737abd716): a gauge class needs an explicit equality test and cannot reveal a discarded sign merely by listing its orbits.

Next: determine the smallest finite algebra or the precise number of marked comparisons necessary under a restricted torsion-oracle model. This note does not address a conjecture about infinitely many primes or reconstruct arbitrary traces.

## Exact replay (Node JS)

The replay enumerates both level-eight linear types and their splitting patterns, verifies the scalar-five switch, and counts both actual F₁₉ examples.

```js
const assert=(q,s)=>{if(!q)throw Error(s)};
const mod=(x,m)=>(x%m+m)%m;
const key=(x,y)=>8*mod(x,8)+mod(y,8);
const fmod=(F,x,y)=>key(F[0]*x+F[1]*y,F[2]*x+F[3]*y);
const split=a=>{const out={};let seen=new Set();
 for(const k of a.keys())if(!seen.has(k)){let j=k,n=0;do{seen.add(j);n++;j=a.get(j);}while(j!==k);out[n]=(out[n]||0)+1;}return JSON.stringify(out);};
const part=k=>Math.min(k,key(-Math.floor(k/8),-(k%8)));
const data={3:new Set(),7:new Set()};let ct=0;
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){
 const det=mod(a*d-b*c,4),tr=mod(a+d,4);
 if(det%2!==1||tr%2!==1)continue;ct++;
 const F=[1+2*a,2*b,2*c,1+2*d].map(x=>mod(x,8));
 const q=mod(F[0]*F[3]-F[1]*F[2],8);
 const A2=[mod(2+5*a,4),mod(5*b,4),mod(5*c,4),mod(2+5*d,4)];
 assert(mod(A2[0]+A2[3],4)===tr&&mod(A2[0]*A2[3]-A2[1]*A2[2],4)===mod(det+2,4),"scalar 5");
 const E=new Map(),X=new Map();
 for(let x=0;x<8;x++)for(let y=0;y<8;y++){
  const k=key(x,y), j=fmod(F,x,y);E.set(k,j);X.set(part(k),part(j));
  assert(fmod(F,Math.floor(j/8),j%8)===key(5*x,5*y),"F squared");
 }
 assert(split(E)==='{"1":4,"2":6,"4":12}'&&split(X)==='{"1":4,"2":3,"4":6}',"cycle census");
 data[q].add([tr,det].join(","));
}
assert(data[3].size===2&&data[7].size===2,"two linear classes");
const p=19, S=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
const chi=x=>x%p===0?0:S.has(mod(x,p))?1:-1;
const N=l=>p+1+Array.from({length:p},(_,x)=>chi(x*(x-1)*(x-l))).reduce((x,y)=>x+y);
assert(N(2)===20&&N(12)===12,"actual F19 witnesses");
console.log(ct,"matrices;",[...data[3]],[...data[7]],"F19 orders",N(2),N(12));
```
