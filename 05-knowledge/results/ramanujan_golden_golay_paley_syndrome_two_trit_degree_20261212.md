# Two trits read the Golden–Golay Paley class at sharp algebraic degree six

[The archived eleven-cell clock](../../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md) identifies the torus labels with F11; the Collatz step acts as multiplication by 4. In [the signed Golay panel](https://github.com/eliottcassidy2000/math/commit/840f08775f1464f2833a2fbafe2d3a16cc9c75bf), write the Golay syndrome x of an error e as Σ e_i θ^i in F243, where θ has order 11. Torus translation is then x↦θx, while multiplication of labels by 3 is x↦x³. Thus the Golden–Collatz step 4=3⁴ on labels is the fourth power of that Frobenius. Neither action is an identification of the rational Collatz states with finite-field syndromes.

There are exactly seven orbit classes: zero, the two singleton signs, the two equal-sign pairs, and the two opposite-sign pairs distinguished by whether the **positive position points to the negative position** in the Paley tournament. Two ternary outputs are necessary by cardinality. The sharp least possible maximum algebraic degree of a two-output invariant reader is **six**, with respect to the five ternary syndrome coordinates. Three outputs can do it at degree five, and degree four cannot recover the opposite-sign distinction regardless of the number of outputs.

## Explicit reader

Use the root of θ⁵+2θ³+θ²+2θ+2=0. Direct reduction gives θ¹¹=1. Since 3 has order five modulo 11, every nontrivial root of T¹¹−1 has degree five over F3. Thus the displayed polynomial is irreducible (a lower-degree factor would have all roots 1, but T¹¹−1 is squarefree and the quotient-root also satisfies the display). For Q={1,3,4,5,9}, orient i→j when j−i∈Q.

Write A_j(x)=Tr(x^(11j)). The two outputs are (A_1+A_2, A_1+A_4+A_11). Their orbit table is:

| Error class | Representative syndrome | (A_1,A_2,A_11,A_4) | Two outputs |
| --- | --- | --- | --- |
| Zero | 0 | 0000 | 00 |
| Positive singleton | 1 | 2222 | 10 |
| Negative singleton | −1 | 1212 | 01 |
| Two positive signs | 1+θ | 1012 | 11 |
| Two negative signs | −1−θ | 2022 | 20 |
| Mixed signs, positive → negative | 1−θ | 0210 | 21 |
| Mixed signs, negative → positive | θ−1 | 0220 | 22 |

The field trace of x^121 is twice the field norm, since the norm already lies in F3. Taking A_11 as trace (not norm unscaled) is important in the output formula. Each A_j is invariant under x↦θx and x↦x³. The 11 translations and 5 square multipliers act transitively on each stated pair class (they act regularly on the 55 Paley arcs). The exact check below independently verifies all 243 weight-at-most-two syndromes and the table.

## Sharp degree

Every function has a unique reduced univariate polynomial over F243, with powers 0 through 242. Invariance under θ multiplication leaves only powers divisible by 11; Frobenius invariance identifies coefficients in each exponent orbit of multiplying by 3 modulo 242 on positive exponents. Output in F3 makes those common coefficients lie in F3: compare the reduced polynomials for f(x)^3 and f(x^3). Thus the invariant space is spanned by constants and A_j for j=1,2,4,7,11,22, the six orbits of positive powers; exponents at residue zero are represented by the positive power 242.

The algebraic degree of a reduced power is its base-three digit sum; moreover the space of polynomial functions of degree ≤d is exactly the span of reduced powers of digit sum ≤d over F243. One inclusion comes from expressing x^e as the product of digit-sum-many Frobenius-linear factors. For the other inclusion, each F3-coordinate is a trace linear functional, hence a linear combination of x,x³,…,x^81. Multiplying d such linearized forms gives a sum of monomials. Cyclic carries use x^243=x and reduce digit count by two each time, and produce only powers of digit sum at most d. Uniqueness of the reduced polynomial precludes cancellation hiding a higher-weight exponent. This proves the needed characterization in both directions. For the six orbits the degrees are respectively 3,4,6,7,5,10.

Therefore below degree six every output is an affine linear combination of the first three coordinates in the table. Those seven triples are distinct, so three degree-five outputs work. Their pairwise differences occupy **all 13 projective directions in F3³**, checked explicitly below. Any affine map F3³→F3² has a nonzero kernel direction, so it identifies at least one pair. This proves the two-output lower bound, including for functions not given initially as power traces. In degree four the last two rows agree on the only allowed nonconstant generators, A_1 and A_2, so the Paley arrow itself is still invisible.

This is a literal arithmetic reader on the syndrome, not just the coincidence that the signed panels and a Pythagorean even leg have 220 entries. It returns an orbit class, not the positions of the original error or a statement of Collatz convergence.

## Replay

Field elements are encoded by five little-endian ternary coefficients, so the generator is encoded by 3. The polynomial search in the first lines recovers the displayed modulus.

```js

const U=x=>{let a=[];for(let i=0;i<5;i++,x=Math.floor(x/3))a.push(x%3);return a};
const K=a=>a.slice(0,5).reduceRight((s,x)=>3*s+((x%3+3)%3),0);
const add=(x,y)=>K(U(x).map((a,i)=>a+U(y)[i]));
const neg=x=>K(U(x).map(a=>2*a));
function prod(x,y,p){const a=U(x),b=U(y),z=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)z[i+j]+=a[i]*b[j];for(let i=8;i>=5;i--)for(let j=0;j<5;j++)z[i-5+j]-=(z[i]%3)*p[j];return K(z)}
function pow(x,n,p){let y=1;while(n){if(n&1)y=prod(x,y,p);x=prod(x,x,p);n=n>>1}return y}
const i=Array.from({length:243},(_,i)=>i).find(i=>pow(3,11,U(i))===1);
const p=U(i);
const tr=x=>[0,1,2,3,4].map(j=>pow(x,3**j,p)).reduce(add,0);
const base=[1,neg(1),add(1,3),neg(add(1,3)),add(1,neg(3)),neg(add(1,neg(3)))];

const vec=x=>[tr(pow(x,11,p)),tr(pow(x,22,p)),tr(pow(x,121,p)),tr(pow(x,44,p))];
const pts=[0,...base].map(vec);
const directions=new Set();
for(let i=0;i<pts.length;i++)for(let j=i+1;j<pts.length;j++){
 let v=pts[i].slice(0,3).map((x,k)=>(x-pts[j][k]+3)%3);
 let a=v.find(x=>x);if(!a)throw Error("collision in three reads");
 directions.add(v.map(x=>x*a%3).join(""));
}
if(directions.size!==13)throw Error("degree-five barrier");
const tags=pts.map(([a,b,c,d])=>((a+b)%3)+""+((a+c+d)%3));
if(tags.join()!=="00,10,01,11,20,21,22")throw Error(tags);
const syndrome=new Map([[0,0]]);
const put=(x,t)=>{if(syndrome.has(x))throw Error("collision");syndrome.set(x,t);};
const H=Array.from({length:11},(_,j)=>pow(3,j,p));
const Q=new Set([1,3,4,5,9]);
for(const h of H){put(h,1);put(neg(h),2);}
for(let i=0;i<11;i++)for(let j=i+1;j<11;j++){
 const a=H[i],b=H[j],plus=Q.has(j-i)?5:6;
 put(add(a,b),3);put(neg(add(a,b)),4);
 put(add(a,neg(b)),plus);put(add(neg(a),b),11-plus);
}
if(syndrome.size!==243)throw Error("not perfect");
for(const [x,t] of syndrome){
 const [a,b,c,d]=vec(x);
 if(((a+b)%3)+""+((a+c+d)%3)!==tags[t])throw Error([x,t]);
}

```
