# Reciprocal Riesel and obstinate wheels are one marked dihedral orbit

Take the old [period-24 Riesel archive](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md). Prime bank (3,5,7,13,17,241) has orders (2,4,3,12,8,24), and modulus M=5,592,405=(2^24−1)/3. The two normalized covering patterns are A=(0,1,0,7,3,23), B=(0,1,0,11,3,7), translated by t∈Z/24 in the respective order coordinates. For a pattern r, let u(r) solve u≡2^r_p (mod p) and v(r)=u(r)^−1 modulo M; choose the positive odd representatives modulo 2M.

Every odd member m of u(r)+2MZ has m−2^n divisible by a named prime for each n≥1; every odd k>241 in v(r)+2MZ has k·2^n−1 composite for each n≥1. For the additive claim a dividing prime could equal the residual, so we must also check m≠2^n+p. This is an actual arithmetic obstruction, not a coverage statistic. For all 48 distinct patterns the 24×6 congruences 2^n+p≡u(r) (mod M) have **no solution**. Thus every positive odd m in these classes is obstinate (including exponent n=0, since m−1 is even and all classes have m>3). The Riesel and obstinate classes from this wheel are exactly the *same set*: inversion is the map A(t)↔B(18−t), with no fixed points. Multiplication by 2 on units mod M (followed by the unique odd lift mod 2M) runs along each 24-cycle. Inversion reverses multiplication by2 and exchanges the two cycles. Therefore the 48 marked CRT classes form a regular action of the dihedral group of order 48. This is a literal recurrent finite structure, not a claim about all Riesel numbers or obstinate numbers.

For the classical k=509203 the inverse odd representative is 10280827, and the minimal odd representative in either set is **509203** among these 48 classes. The additive progression is much stronger than a finite obstinate test and needs no extra guarding prime because the equality check is empty. This does not prove 509203 smallest Riesel number globally, nor smallest obstinate number globally.

## Divergent tower realization

The newly linked [A finite group with divergent automorphism tower](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), Theorem 1 and the paragraph 'Other starting groups' after its proof, explicitly permit replacing its four odd primes 3,5,7,11 by any four distinct odd primes. The variable 2-group and resulting F4 induction are independent of their values; only the complete affine factor changes. Its Lemma 2 is the formula Aut(J0×H) ≅ K×(Z(H)^4⋊Aut H), using the four independent binary characters. Thus applying the authors' theorem to every four-subset of our six Riesel primes gives 15 distinct starting group orders

    G0 = (product of D_{2p} for p in keep) × C2^4 × (F2^3 ⋊_J C4),
    |G0| = 8192 product_(p in keep) p.

All have the same center rank evolution and cubic logarithmic growth according to the linked proof. This is an application of the source's theorem, not an independent formal audit. The ordinary type loop vs divergent type distinction in the paper settles its own question if correct, not positive Collatz; no Collatz equivalence follows.

There is a quantitative 6-to-2 dictionary: the two omitted primes label an edge of K6 (15 choices), leaving four independent characters in the tower engine. The minimum number of uncovered phases of the classical 24-wheel over the fifteen four-subsets is two, attained four times. The unique smallest-order tower starting group, retaining {3,5,7,13}, attains that minimum with holes {3,15}. Its initial order is 11,182,080; the odd CRT modulus is 11,184,810. This near equality is *exactly* explained by the omitted pair: 17·241=4097=2^12+1 and 3·5·7·13=1365=(2^12−1)/3, so
    2M/|G0| = 4097/4096,
    2M−|G0| = 2730.
The 15 labels are canonically K6 edges; equality to Petersen's edge count is a numerical echo, not a canonical Petersen identification.

```json
[{"omit":[17,241],"holes":[3,15],"order":11182080,"gain":36},{"omit":[13,241],"holes":[3,19],"order":14622720,"gain":48},{"omit":[7,241],"holes":[3,11],"order":27156480,"gain":96},{"omit":[7,13],"holes":[11,19],"order":503439360,"gain":1920},{"omit":[13,17],"holes":[7,15,19],"order":207298560,"gain":720},{"omit":[7,17],"holes":[11,15,23],"order":384983040,"gain":1440},{"omit":[5,241],"holes":[1,3,9,13,21],"order":38019072,"gain":144},{"omit":[5,17],"holes":[1,9,13,15,21],"order":538976256,"gain":2160},{"omit":[5,13],"holes":[1,9,13,19,21],"order":704815104,"gain":2880},{"omit":[5,7],"holes":[1,5,9,11,13,17,21],"order":1308942336,"gain":5760},{"omit":[3,241],"holes":[0,3,4,6,10,12,16,18,22],"order":63365120,"gain":288},{"omit":[3,17],"holes":[0,4,6,10,12,15,16,18,22],"order":898293760,"gain":4320},{"omit":[3,13],"holes":[0,4,6,10,12,16,18,19,22],"order":1174691840,"gain":5760},{"omit":[3,5],"holes":[0,1,4,6,9,10,12,13,16,18,21,22],"order":3054198784,"gain":17280},{"omit":[3,7],"holes":[0,2,4,6,8,10,11,12,14,16,18,20,22],"order":2181570560,"gain":11520}]
```

## Exact code (integer products here are <2^53)
```js
const P=[3,5,7,13,17,241], D=[2,4,3,12,8,24], M=P.reduce((a,b)=>a*b,1);
function inv(a,p){let x=1;while(a*x%p!==1)x++;return x}
function crt(cs){return cs.reduce((s,c,i)=>{let n=M/P[i];return(s+c*n*inv(n%P[i],P[i]))%M},0)}
let rows=[];
for(let [type,R] of [["A",[0,1,0,7,3,23]],["B",[0,1,0,11,3,7]]])for(let t=0;t<24;t++){
 let r=R.map((v,i)=>(v+t)%D[i]);
 if(Array.from({length:24},(_,e)=>e).some(e=>!P.some((p,i)=>e%D[i]===r[i])))throw Error("not cover");
 let a=crt(r.map((v,i)=>2**v%P[i])),b=crt(r.map((v,i)=>inv(2**v%P[i],P[i]))),m=a&1?a:a+M,k=b&1?b:b+M;
 for(let p of P)for(let n=0;n<24;n++)if((2**n+p)%M===a)throw Error("prime equality");
 rows.push({type,t,r,m,k})
}
if(new Set(rows.map(x=>x.m)).size!==48)throw Error("duplicate");
for(let x of rows){let y=rows.find(z=>z.m===x.k);if(!y||x.type===y.type||(x.t+y.t)%24!==18)throw Error("inverse")}
console.log(Math.min(...rows.map(x=>x.k)),Math.min(...rows.map(x=>x.m)));
const r=rows.find(x=>x.k===509203).r,C=Array.from({length:24},(_,e)=>P.filter((p,i)=>e%D[i]===r[i]));
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let omit=[P[i],P[j]],keep=P.filter(p=>!omit.includes(p)),holes=C.flatMap((a,e)=>a.every(p=>omit.includes(p))?[e]:[]);console.log(omit,holes,8192*keep.reduce((a,b)=>a*b,1))}
```

Three older routes: [Riesel Chan–Pak exact conditional descent](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md) uses the actual phase and a realizable tournament factor, [Zsigmondy wheel atlas](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md) builds covers from the primitive divisor orders, and [24 Golay obstruction](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) distinguishes the true dihedral slot action from a nonexistent cyclic Golay coordinate action.
