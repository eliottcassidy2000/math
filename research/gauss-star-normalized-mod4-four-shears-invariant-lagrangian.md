# The normalized rational star specializes the universal mod-four obstruction away

This is an explicit specialization of [the universal no-invariant-Lagrangian collision algebra](https://github.com/eliottcassidy2000/math/blob/872014aaa7dffae695920760edb110dc7b9b48c9/research/gauss-universal-kummer-character-mod4-collision-no-invariant-lagrangian.md) to the branch configuration of the [rational pure-triple star](https://github.com/eliottcassidy2000/math/blob/0e6cc3c3d99f852a0960bfa4531610b01ebff40a/research/gauss-erdos-quadratic-pure-triple-matching-exclusion-star-normal-form.md). We use the **monic normalized character quotients over C(s)**. Extra arithmetic twists of individual curves must be retained if present; no assertion over Q(s) or for all specialized number-field stars follows.

**Theorem.** For this normalized geometric generic star family there is an explicit invariant Lagrangian in the 34-dimensional A[2] for every mod-four displacement operator. Thus a first rational quotient exists with entirely rational second 2-torsion over C(s). This is exactly the opposite of the generic independent branch family: the special collision geometry removes the operators that isolate the individual symplectic blocks.

## Four named shears from rational branch differences

Normalize central forms as F,F+H,F+lambda H. On u=F/H the fourth ratio satisfies z²=-3u²-2(1+lambda)u-lambda. The four triple phase values in u are infinity,-1/2,-lambda/2,-(1+lambda)/2. The two additional deck branch values are r±=(-(1+lambda) ±sqrt(lambda²-lambda+1))/3. Parametrize the deck splitting field by
 lambda=(2s+1)/(1-s²), sqrt(lambda²-lambda+1)=(s²+s+1)/(1-s²).
Then the five finite labels A,B,C,R,S have coordinates
```
A=-1/2
B=(2s+1)/(2(s²-1))
C=(2+2s-s²)/(2(s²-1))
R=-(2s+1)/(3(s+1))
S=1/(s-1).
```
With common denominator 6(s²-1), their numerators are -3(s²-1),3(2s+1),3(2+2s-s²),-2(2s+1)(s-1),6(s+1). The ten numerator differences are
```
AB=-3s(s+2), AC=-3(2s+1), AR=(s-1)^2, AS=-3(s+1)^2,
BC=3(s²-1), BR=(2s+1)^2, BS=-3,
CR=(s+2)^2, CS=-3s², RS=-4(s²+s+1).
```
For monic double quotients the mod-four monodromy is additive in the winding numbers of the pair differences: pure braid collision i,j acts by the square transvection 1+2N_ij, and matrices of this form multiply additively modulo four. Therefore loops around the punctures have only the four displacement generators:
- N_AB at s=0,-2;
- N_AC at s=-1/2 (and the other representative at infinity);
- N_RS at the roots of s²+s+1;
- M=sum_{i<j,ij!=BC} N_ij at s=±1.
Even numerator valuations do not add further generators. These puncture loops generate the monodromy over C(s).

Let E be identity on odd finite-support blocks and zero on even ones. Summing all ten pair transvections gives E: on a block T, the complete-graph incidence operator sends x_i to |T|x_i+sum_j x_j; choose the even-subset representative with infinity absent, so sum_j x_j=0. For even T the operator is zero and for odd T it is identity. Hence M=E+N_BC. The generator set is markedly smaller than all ten independent collision operators. Its span, not just its cardinality, matters.

## Literal 17-dimensional invariant Lagrangian

Write V_T for the symplectic even-subset block of the finite support T, with infinity included when |T| is odd. The full V is the direct sum over |T|>=3.

For the four supports containing ABC, the triangle classes δ_AB,δ_AC span identical symplectic planes. Pair the odd-support planes ABC and ABCRS diagonally, and the even-support planes ABCR and ABCS diagonally. Each diagonal has dimension two and is isotropic because the same pairing appears twice in characteristic two. Both triangle generators and E act identically on the matched planes, while N_RS acts trivially on them (the pair RS is disjoint). In the remaining two-dimensional orthogonal plane of V_ABCRS choose the line δ_RS. These are five invariant isotropic dimensions inside the ten-dimensional direct sum of the four blocks.

Every other block has dimension two. If it contains exactly two of ABC, choose their pair line. If it contains exactly one of ABC, it has both R,S and we choose δ_RS. The Rs transvection either vanishes, or preserves the selected line: in the only relevant support with two of ABC and both RS, the two pair classes are complementary and hence identical in that block. E is scalar on each of these blocks. This yields twelve more invariant isotropic lines. Summing gives a dimension-17 invariant isotropic subspace L, hence a Lagrangian.

All A[2] over C(s) is rational because the branch labels are rational. The quotient by L is therefore defined there, and its whole 2-torsion is rational by the displacement criterion (the Galois displacement on B[2] is M_sigma(l) mod L). This does NOT imply that every further quotient chain descends, nor that all arithmetic twists preserve the two diagonal pairs. The exact effect of twisting factors is a further joint mark.

## Exact finite replay of Lagrangian and generator invariance
Run as JS function body:
```js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const S=[];for(let t=1;t<32;t++)if(pop(t)>=3)S.push({t,s:t|(pop(t)%2?32:0)});
const canon=(x,s)=>x&(s&-s)?x^s:x;
const v=(t,x)=>{let i=S.findIndex(z=>z.t===t);return BigInt(canon(x,S[i].s))<<BigInt(6*i)};
const L=[v(7,3)^v(31,3),v(7,5)^v(31,5),v(15,3)^v(23,3),v(15,5)^v(23,5),v(31,24)];
for(let {t} of S)if((t&7)!==7)L.push(v(t,pop(t&7)===2?t&7:24));
function dot(x,y){let a=0;for(let i=0;i<S.length;i++)a^=pop(Number(((x&y)>>BigInt(6*i))&63n))&1;return a}
function N(x,a,b){let y=0n,mask=(1<<a)|(1<<b);for(let i=0;i<S.length;i++){let {t,s}=S[i];if((t&mask)!==mask)continue;let u=Number((x>>BigInt(6*i))&63n);if(pop(u&mask)%2)y^=BigInt(canon(mask,s))<<BigInt(6*i)}return y}
function M4(x){let y=0n;for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)if(a!==1||b!==2)y^=N(x,a,b);return y}
let basis=new Map();function red(x){while(x){let p=x.toString(2).length;if(!basis.has(p))break;x^=basis.get(p)}return x}for(let x of L){let y=red(x);if(!y)throw Error("dep");basis.set(y.toString(2).length,y)}for(let x of L)for(let y of L)if(dot(x,y))throw Error("not iso");
for(let x of L)for(let y of [N(x,0,1),N(x,0,2),N(x,3,4),M4(x)])if(red(y))throw Error("not invariant");
return {blocks:S.length,dim:L.length,checks:L.length*L.length+4*L.length};
```
All 357 direct pairing and generator checks pass on the 16 positive-genus character blocks.

Three archive lenses: [complementary even/odd norm squareclass densities](https://github.com/eliottcassidy2000/math/commit/976da0191eb334e4e08e5f2ef003907bbe44cd13) motivates explicit parity of each rational difference; [dyadic block rigidity and two-ray slopes](https://github.com/eliottcassidy2000/math/commit/0b54bf74cb4535a8e4a6b40c5cdfec16fcfe60a6) distinguishes matching full blocks from independently ranked marginals; [exact three-parameter plus-two family](https://github.com/eliottcassidy2000/math/commit/0df1a5eda8c9dac2fb6cba691ed441f9488a7e89) is a structural echo of the actual ABC versus RS splitting. Geometric-function-field rationality only; no global arithmetic or absolute shtuka theorem.
