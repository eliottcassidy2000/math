# Collatz 27: a square-to-Hamming Pell law and an elliptic residue table

The integer seed 27, the modulus 27, the degree-two Moore cycle C₂₇ and the field F₂₇ are not interchangeable. There are nevertheless two exact bridges and a sharp obstruction to identifying their dynamics.

## The degree-two cycle and the 364 on the actual orbit

An odd n=2r+1 cycle has degree two and diameter r and attains the undirected Moore bound 1+2r. This is the [archive's degree-two exception](https://github.com/eliottcassidy2000/math/commit/a64a29a233980143ca5df41acf65363abf03d3f0), not the diameter-two higher-degree Moore problem. Its radius and successor r,r+1 give the primitive Pythagorean triple

    (n, B, B+1),    B=2r(r+1)=(n²−1)/2.

This is also an exact binary-matrix statistic of **every regular tournament of order n**. Its adjacency matrix has r ones and r+1 zeros in each row and column. In each of a row's r one-positions, r+1 other rows differ; in each of its r+1 zero-positions, r other rows differ. Hence the total Hamming distance from any one row is exactly B. In the round tournament on a cyclic addition table, label an arc i→j when j−i modulo n lies in 1,…,r. Its rows are cyclic interval windows, so their pair distances are exactly twice the C_n distances. At n=27, Paley(27) has the *same* total 364 but every distinct row pair is at distance 14, since there are six common out-neighbors. One total does not identify the geometry.

Now ask when B is a **single odd Collatz image of a perfect square**. This is the equation

    3s²+1 = (n²−1)/2  ⟺  n²−6s²=3.

All positive solutions are given by

    n+s√6 = (3+√6)(5+2√6)^k,  k≥0.

To prove exhaustiveness, multiply by a suitable integral power of the norm-one unit 5+2√6 to put the positive real value in [√3,(5+2√6)√3). The new second coefficient lies in 0≤s<2√3, so testing 0,1,2,3 gives the sole reduced pair (3,1). The first nontrivial size is therefore **27**, with s=11; the next is 267 with s=109. At 27, the triple is **(27,364,365)** and the original Collatz orbit actually visits **121→364** at moves 16→17 from the seed. Thus this is an exact first occurrence for *square-to-regular-tournament Hamming totals*, not a reason the whole excursion lasts so long. The endpoint triangle is also the unique primitive Pythagorean triple with leg 27: (c−b)(c+b)=27² gives (27,36,45), (27,120,123), (27,364,365), only the last primitive.

For the ordinary [Collatz convention](https://arxiv.org/abs/2111.02635), the replay checks descent below 27 at step 96, passage through 1 at step 111, and peak 9,232. These are finite checks; the Pell family does not make any statement about general Collatz termination or about whether its later members meet their own corresponding square.

## A group table that implements exactly two inverse residue reads

Use F₂₇=F₃(t) with t³=t+1. The explicit curve from [Parmenides's concurrent clock calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359), found independently by the replay here, is

    E: y²=x³+x²−t,    G=(1+t,1+t+t²).

Direct addition gives 27 points and G of order 27, with [9]G=(2+t,1−t). Name a residue j by A_j=[j]G. Under this chart the group table is A_i+A_j=A_(i+j); the round binary matrix is obtained by keeping only differences G,…,[13]G. Keeping just ±G gives C₂₇. This is the additive group of an elliptic curve, not the additive group of F₂₇ (whose nonzero elements all have order three).

Use the shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. For a target y:

- The even predecessor is 2y. On A_y this is the genuine elliptic doubling map. Its phase cycles have sizes 18 on units, 6 on nonzero multiples of 3 not 9, 2 on nonzero multiples of 9, and 1 at zero.
- An odd predecessor x must satisfy 3x=2y−1. In the table, **the exact residue relation** is [3]A_x=[2]A_y−G. It is empty unless y≡2 mod 3, and otherwise one coset of the order-three kernel E(F₂₇)[3]. It does not give a single odd predecessor mod 27: changing y by 27 changes x by 18. One more ternary digit (mod 81) selects the correct one.
- In ordinary inverse Collatz, 27 itself has only the even-ancestor ray 27·2^j, because all these values are divisible by three; every multiple of three has the same lack of an odd predecessor. In the shortcut system the residue modulus 27 arises separately: k consecutive odd inverse steps give x+1=(2/3)^k(y+1), so k=3 forces exactly y≡−1 mod 27 (subject to positivity on the positive-integer orbit).

Parmenides indexes all odd predecessors of 41 by their **clock index** j, so his 27-cycle carries forward increments of j to elliptic translations. The chart above instead indexes **the residue itself** and transports genuine residue doubling. Under the residue chart, the predecessor-family advance is A↦[4]A+G, not translation by G. Both tables are useful; identifying them would lose the difference between an additive operation and a labeled enumeration.

This extends the [27-site Pythagorean transport](https://github.com/eliottcassidy2000/math/commit/13bf5e72ddb987411a17814a3e1c03980441c56e), which compared a three-dimensional unit-distance box with a collapsed planar walk, and the [sharp dyadic Collatz-27 descent cylinder](https://github.com/eliottcassidy2000/math/commit/8d2cd2e6a387729eea8c53118ca3b2c1669c5f98), which quantifies first descent. The new Pell law selects the geometry of a single visible step, not the timing of the whole descent.

## Replay

Check all 729 elliptic table entries and each pair of round and Paley rows, the 27 orbit, and the reduced Pell interval.

```js
const q=27,A=Array.from({length:q},(_,i)=>i);
const add=(a,b)=>[1,3,9].reduce((s,p)=>s+((Math.floor(a/p)%3+Math.floor(b/p)%3)%3)*p,0);
const neg=a=>add(a,a),sub=(a,b)=>add(a,neg(b));
function mul(a,b){
 const t=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)
  t[i+j]+=(Math.floor(a/3**i)%3)*(Math.floor(b/3**j)%3);
 for(let i=4;i>=3;i--){t[i-2]+=t[i];t[i-3]+=t[i];}
 return t.slice(0,3).reduce((s,x,i)=>s+(x%3)*3**i,0);
}
const I=A.map(a=>A.find(x=>mul(a,x)===1));
const sq=x=>mul(x,x),cube=x=>mul(sq(x),x);
const f=x=>add(add(cube(x),sq(x)),6);
if(!f(0))throw Error("singular");
const E=[null];for(const x of A)for(const y of A)if(sq(y)===f(x))E.push([x,y]);
function plus(P,Q){
 if(P===null)return Q;if(Q===null)return P;
 const [a,b]=P,[c,d]=Q;
 if(a===c&&add(b,d)===0)return null;
 const m=a!==c?mul(sub(d,b),I[sub(c,a)]):mul(add(a,a),I[add(b,b)]);
 const x=sub(sub(sub(sq(m),1),a),c);
 return [x,sub(mul(m,sub(a,x)),b)];
}
const G=[4,13], L=[null];for(let j=1;j<27;j++)L.push(plus(L[j-1],G));
const key=JSON.stringify;
if(E.length!==27||new Set(L.map(x=>key(x))).size!==27||
   !L.every(x=>E.some(y=>key(x)===key(y)))||plus(L[26],G)!==null||
   key(L[9])!=="[5,7]")throw Error("elliptic generator");
const mod=x=>(x%27+27)%27;
const T=(i,j)=>mod(j-i)>0&&mod(j-i)<=13;
const S=new Set(A.slice(1).map(sq));
for(const i of A)for(const j of A){
 if(key(plus(L[i],L[j]))!==key(L[mod(i+j)]))throw Error("addition table");
 if(i===j)continue;
 const d=Math.min(mod(j-i),mod(i-j));
 if(A.filter(k=>T(i,k)!==T(j,k)).length!==2*d)throw Error("cycle metric");
 if(A.filter(k=>S.has(sub(k,i))!==S.has(sub(k,j))).length!==14)throw Error("Paley distance");
}
function orbit(x){const h=[x];while(x!==1){x=x%2?3*x+1:x/2;h.push(x);}return h;}
const H=orbit(27);
if(H.length!==112||H[16]!==121||H[17]!==364||
 H.findIndex(x=>x<27)!==96||Math.max(...H)!==9232)throw Error("27 orbit");
for(let n=1;n<27;n++)if(orbit(n).length>=H.length)throw Error("not first record");
let roots=[];
for(let s=0;s*s<12;s++){
 const a=Math.floor(Math.sqrt(3+6*s*s));
 if(a*a-6*s*s===3)roots.push([a,s]);
}
if(key(roots)!=="[[3,1]]")throw Error("Pell interval");
console.log({elliptic:E.length,G,nine:L[9],collatz:H.length-1,first:H.findIndex(x=>x<27),root:roots});
```
