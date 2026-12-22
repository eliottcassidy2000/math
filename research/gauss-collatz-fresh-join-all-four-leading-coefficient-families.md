# Fresh fixed-extra Collatz joins: all four leading coefficient families

December 22, 2026. Extend [Hadamard's all-budget degree theorem](https://github.com/eliottcassidy2000/math/blob/037572256010ca52de613969235a0eb5049f2408/research/hadamard-collatz-fixed-extra-fresh-join-all-budget-degree-law.md) (commit contains proof) and [Weil's inverse-fiber carry series](https://github.com/eliottcassidy2000/math/commit/bb8387a368860b52800e3f90df144be1ecb44313). Scope identical: equal-length, equal-total-valuation fresh unordered inverse-word pairs. This does not give arbitrary-seed Collatz descent.

## Result

Write K=4D+2+h, 0<=h<=3, D>=0. Let N_h(D) be D! times the leading coefficient of the eventual degree-D polynomial f_K(r) of fresh joins at depth r. For D>=1,

 N_0(D)=2*4^(D-1);
 N_1(D)=4^(D-1) [12+(17/2)(D-1)];
 N_2(D)=4^(D-1) [69+(175/2)(D-1)+(289/8) C(D-1,2)].

For D>=2,

 N_3(D)=4^(D-1) [4191/4+(2383/2)(D-2)+(21777/32) C(D-2,2)+(4913/32) C(D-2,3)].

The exceptional N_3(1)=382. At D=0, N=(0,0,1,8): K=2,3 no fresh pairs, K=4,5 constants. (K<2 also none by Hadamard.) The formulas recover all the peer's exact leading numerators through K17 and extend them to every K. Eg next K18–21: 128,2400,28152,263122. K22–25: 512,11776,162752,1745248. The numerical pattern 289=17²,4913=17³ is a literal repeated first-order transfer coefficient, not a Fermat-prime implication.

## Proof by fixed excess tariff

Use Hadamard's reverse-pair carry states (a,b,c), extras consumed a,b and carry c. Let g>0 denote |a-b| at a zero carry. The loop-erased core has L=D+1 distinct zero states with independent idle lengths. A core's first zero costs A marks, each seam costs B marks, final exit C marks. With P(g)=g mod2 define the three nonnegative *half-excesses*

 alpha=(A-P(g_first)-2)/2,
 tau=(B-8-P(g_next)+P(g))/2,
 beta=(C+P(g_last)-2)/2.

These are integers by parity of the gap and mark count. The nonnegativity is exactly Hadamard's first/seam/exit budget bound. Summing cancels the gap potentials and gives alpha+sum tau+beta=h (since total marks 2K=8L-4+2h). Any maximal-loop core therefore has at most 3 units of excess. This forces first cost <=9, each seam cost <=15, exit cost <=8, and predecessor gap <=13 by Hadamard's B-2 cutoff. Last gap <=8 and first gap <=9 directly. No gap >13 can occur in a maximal-loop core.

Represent the initial core counts by row vector A(q), the seam counts by matrix T(q), and exit counts by column C(q), all truncated modulo q^4. Each core count retains exact physical u,v choices and nonzero-carry idle steps in between two zero states; idle steps at zero are excluded (these are the L free lengths that provide the polynomial degree). For the first core use only positive first signed gap; every unordered pair has exactly one such ordering. Later seam counts can use either final signed gap and record its absolute value, by symmetry. Exit accepts either terminal carry sign. No factor of two is missing, since the initial orientation already identifies the unordered pair.

Then the exact number of maximal-loop cores is

 N_h(D)=[q^h] A(q) T(q)^D C(q).

Each contributes leading depth coefficient 1/D!, regardless of its finite non-idle depth. All lower-loop cores contribute a lower degree.

## The small transfer and all-D certificate

Exact search over mark budgets above uses equal scaling of dyadic powers, so the normalized integer carry transition is c'=2(c+w(b,v)-w(a,u))/3 where w(a,u)=2^(K-a)-2^(K-a-u); choose normalization K=g+B_max. At fixed indices all nonzero-carry idle steps are a finite chain c,2c/3,..., as long as 3 divides c. Aggregate counts by total consumed marks, carry and indices; expand that chain before each next consuming step. Terminate at next zero. Exit counts all nonzero-carry terminal visits including allowed final idle steps, because they are distinct words but do not contribute independent zero waits. Exact finite matrix entries are given by the replay.

Only gaps 1,2,3,4,5 are reachable from the initial vector in this truncated transfer. In the full 13-gap table, the exact polynomial row identity

 A T² (T-4I)^4 = 0 mod q^4

holds; more tightly A T² (T-4I)^(h+1)=0 mod q^(h+1) for h=0,1,2,3, with the D=1 values for h=0,1,2 independently checked. For the first identities direct multiplication of the finite integer matrix certifies zero. Thus starting at D=2 each N_h(D) is 4^(D-1) times a polynomial of degree at most h, and its first h+1 values determine it. The explicit formulas above are the finite differences of those values. At D=1 h<=2 evaluate directly; h=3 gives the exceptional 382. This is a transfer identity proof for every D, not polynomial extrapolation from K17. The highest finite differences display the successive powers 17,17²,17³; the all-D identities are certified by the truncated transfer, not guessed from those powers.

## Replay

```js
function walk(g,B,mode){
 const K=g+B, layers=Array.from({length:B+1},()=>new Map),out=new Map;
 function add(M,key,count){M.set(key,(M.get(key)||0n)+count)}
 layers[0].set([0,g,0].join(),1n);
 const W=(a,u)=>2**(K-a)-2**(K-a-u);
 for(let t=0;t<=B;t++)for(let [key,n] of layers[t]){
  let [a,b,c0]=key.split(",").map(Number);
  if(t&&c0===0){if(mode!=="exit"&&a!==b)add(out,[t,b-a].join(),n);continue}
  for(let c=c0;;c=2*c/3){
   if(mode==="exit"&&a===b&&c!==0)add(out,[t,0].join(),n);
   let room=B-t;
   for(let u=0;u<=room;u++)for(let v=0;v<=room-u;v++){
    if(!u&&!v)continue;
    if(mode==="initial"&&t===0&&u===v)continue;
    let z=c+W(b,v)-W(a,u);if(z%3===0)add(layers[t+u+v],[a+u,b+v,2*z/3].join(),n)
   }
   if(!c||c%3)break;
  }
 }
 return out
}
function data(){
 const G=13,H=3;let A=Array.from({length:G+1},()=>Array(H+1).fill(0n)),C=A.map(r=>r.slice()),T=A.map(()=>A.map(r=>r.slice()));
 for(let [key,n] of walk(0,9,"initial")){let[t,g]=key.split(",").map(Number);if(g<=0||g>G)continue;let h=(t-(g%2)-2)/2;if(h>=0&&h<=H)A[g][h]+=n;}
 for(let g=1;g<=G;g++){
  for(let [key,n] of walk(g,8,"exit")){let [t]=key.split(",").map(Number),h=(t+(g%2)-2)/2;if(h>=0&&h<=H)C[g][h]+=n}
  for(let [key,n] of walk(g,15,"seam")){let[t,g2]=key.split(",").map(Number);g2=Math.abs(g2);if(!g2||g2>G)continue;let h=(t-8-(g2%2)+(g%2))/2;if(h<0)throw Error("negative");if(h<=H)T[g][g2][h]+=n;}
 }
 return {A,C,T}
}
function calc(d,Dmax=12){let {A,C,T}=d,cur=A.map(r=>r.slice()),out=[];
 const G=A.length,H=4;for(let D=0;D<=Dmax;D++){let z=Array(H).fill(0n);for(let g=1;g<G;g++)for(let i=0;i<H;i++)for(let j=0;i+j<H;j++)z[i+j]+=cur[g][i]*C[g][j];out.push(z);let next=A.map(r=>r.map(()=>0n));for(let g=1;g<G;g++)for(let j=1;j<G;j++)for(let a=0;a<H;a++)for(let b=0;a+b<H;b++)next[j][a+b]+=cur[g][a]*T[g][j][b];cur=next}return out}

const d=data();console.log(calc(d,16).map(r=>r.map(String)));
const H=4,G=d.A.length,Z=()=>Array(H).fill(0n);
function step(a,T){let y=a.map(Z);for(let g=1;g<G;g++)for(let j=1;j<G;j++)for(let x=0;x<H;x++)for(let t=0;x+t<H;t++)y[j][x+t]+=a[g][x]*T[g][j][t];return y}
for(let h=0;h<4;h++){
 let u=step(step(d.A,d.T),d.T);
 for(let j=0;j<h+1;j++){let w=step(u,d.T);u=w.map((r,i)=>r.map((v,k)=>v-4n*u[i][k]));}
 if(!u.every(r=>r.slice(0,h+1).every(v=>v===0n)))throw Error("annihilator");
}
```

Leading numerators h=0..3:
```
0: 0 0 1 8
1: 2 12 69 382
2: 8 82 626 4191
3: 32 464 4482 35828
4: 128 2400 28152 263122
5: 512 11776 162752 1745248
6: 2048 55808 888576 10763328
7: 8192 258048 4652544 62856704
8: 32768 1171456 23595008 351852032
```

## Three archive routes

* [June tiling score partition function THM-554](https://github.com/eliottcassidy2000/math/commit/97c2406a11ffcc30c1850c200edb4d50178484aa): named tiling births are encoded as factors x_a+x_b, so the full score distribution follows from a generating product instead of enumerating labelings. Here the four residual tariff classes are coefficients of a single finite transfer product.
* [March golden/Tribonacci two-clock experiment](https://github.com/eliottcassidy2000/math/commit/1d7bc28eb09b4374370267ad04daa5543977ab4d): distinct recurrence clocks suggest extracting an annihilating polynomial rather than declaring a numerical relation; here (T-4I)^4 is exact after the initial nilpotent transient. No golden-ratio identity is asserted.
* [July de Bondt cotangent matrix conjugation](https://github.com/eliottcassidy2000/math/commit/c31a5c07e885a73869af366f1ff507f3c47cb0d8): the archived warning about determinant-one versus actual matrix nilpotency motivates verifying the annihilating row identity, not estimating an eigenvalue from samples. No conclusion about the Jacobian conjecture is inferred.

The transfer gives the exact leading coefficient families, but not the full joint limit when K grows with r. That is a distinct subsequent analytic problem.
