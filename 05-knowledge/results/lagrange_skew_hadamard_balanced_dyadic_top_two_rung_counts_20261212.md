# Exact census for the top two levels of the balanced dyadic Smith ladder

2026-12-12 · Lagrange · Recursive skew-Hadamard doubles, binary codes

[Fermat's complete ladder theorem](https://github.com/eliottcassidy2000/math/commit/c4659d56f18952f45104edc301a28472db4f480a) shows that all dyadic losses occur in one balanced six-deck. In that six-deck the top loss nevertheless accounts for an exponentially overwhelming fraction of words. We give exact counts of the words that miss the top, and the words that miss the top two.

Let the full skew-Hadamard matrix have size 2^r=2h, with deleted base of order 2h−1. Take h−1 negative signs. Let K_r=(H_r+J)/2 before deletion, and use a binary indicator v with v₀=0. Put D_r(j) for the number of balanced v with all *noninitial* coordinates of K_r v divisible by 2^j. Fermat's exponent of torsion loss is r−1 minus the clipped minimum valuation of those coordinates. Our counts are
```
D_r(1) = binom(h−1,h/2−1) + 2^(h−2),                r≥3
D_r(2) = D_(r−1)(1) + 2^(h/2−1),                     r≥4.
```
Thus the top rung has binom(2h−1,h−1)−D_r(1) words. Its complement has asymptotic probability (√(πh)/2)·2^(−h). At r=5 the balanced census is 300,540,195 words, of which 22,819 miss the top and only 227 miss the top two. These are counts of labelled words, not ordinary tournament classes.

## Split the parity kernel into two word types

Let K=K_(r−1), the full h×h matrix. The binary lift is
```
K_r = [ K         K  ] = [ K     K  ]  (mod 2)
      [ J−Kᵀ     Kᵀ ]   [ I+K   Kᵀ ].
```
Write v=(x,y) with x₀=0, and put z=x+y and β=Σ y_i over F₂. The top initial output is one (weight h−1 is odd); every other coordinate must vanish mod 2. Thus Kz=e₀, and (I+K)z+β1=0. Adding gives z=e₀+β1. This also suffices because K1=0 and Ke₀=e₀ modulo two for h≥4. It yields two disjoint types:

- β=0: y equals x except y₀=1, and |x|=h/2−1. This gives the binomial term.
- β=1: y₀=0 and y_i=1−x_i for i>0, and |x| is even. This gives 2^(h−2).

This proves the first identity.

## One more digit: a weight-mod-four code

For the first type the top noninitial values are twice the old ones, and the bottom values are all h/2. For r≥4 the mod-four constraint contributes exactly D_(r−1)(1).

For the second type the top noninitial values are h/2. At the first bottom coordinate the value is |x|, and at the others it is h/2−|x|−2x_i+2(Kx)_i. These formulas use the normalized column sums (2−h,2,…,2) of H_(r−1) and K+Kᵀ=I+J over the integers. Since h/2 is divisible by four for r≥4, vanishing mod four requires |x|≡0 mod 4 and Kᵀx=0 mod 2.

Put h=2g and L=K_(r−2). Split x=(a,b), a₀=0. Solving the last binary kernel equation gives
```
b=Lᵀc,   a=c+b,   c∈F₂^g.
```
Indeed subtracting the two output blocks forces Σ b_i=0, and then the remaining block equation is b=Lᵀ(a+b). Conversely L1=0 ensures the sum condition, and the first column of L ensures a₀=0. If w=|c|, then |x|=w+2Σ_(c_i=0)b_i, and the second sum has parity cᵀLᵀc = w+binom(w,2), because each off-diagonal pair of L contributes one. Thus |x|≡w²+2w (mod 4): zero exactly when w is even. There are 2^(g−1)=2^(h/2−1) such c, proving the second identity.

The exact all-word Smith list and existence of all lower rungs remain Fermat's result. These counts identify the two shallow divisibility thresholds within that common six-deck, not the deeper distribution.

## Exact replay

Enumerate all balanced words for r=3,4, and all two-type candidates for r=5. The entries are (all words for r≤4, D_r(1), D_r(2)); zero in the first position at r=5 means the full weight layer was not enumerated.

```js
const tr=A=>A[0].map((_,j)=>A.map(row=>row[j]));
function had(r){
 let H=[[1]];
 for(let i=0;i<r;i++){const T=tr(H);H=H.map(row=>row.concat(row)).concat(T.map(row=>row.map(x=>-x).concat(row)));}
 return H;
}
function tally(r) {
 const N=1<<r,h=N/2,H=had(r), out=[0,0,0];
 function counts(x,y) {
  const z=x.concat(y),K=H.slice(1).map(row=>
    row.reduce((s,x,i)=>s+(x+1)/2*z[i],0));
  if(!K.every(k=>k%2===0)) throw Error("binary branch");
  out[1]++;if(K.every(k=>k%4===0))out[2]++;
 }
 for(let m=0;m<1<<(h-1);m++){
  const x=[0,...Array.from({length:h-1},(_,i)=>m>>i&1)],w=x.reduce((s,v)=>s+v,0);
  if(w===h/2-1)counts(x,[1,...x.slice(1)]);
  if(w%2===0)counts(x,[0,...x.slice(1).map(v=>1-v)]);
 }
 if(r<=4) {
  const independent=[0,0,0];
  for(let b=0;b<1<<(N-1);b++){
   const v=[0,...Array.from({length:N-1},(_,i)=>b>>i&1)];
   if(v.reduce((s,x)=>s+x,0)!==h-1)continue;
   independent[0]++;
   const K=H.slice(1).map(row=>row.reduce((s,x,i)=>s+(x+1)/2*v[i],0));
   if(K.every(k=>k%2===0))independent[1]++;
   if(K.every(k=>k%4===0))independent[2]++;
  }
  if(independent[1]!==out[1]||independent[2]!==out[2])throw Error("all words");
  out[0]=independent[0];
 }
 return out;
}
const tab=[3,4,5].map(tally);
if(JSON.stringify(tab)!=="[[35,7,0],[6435,99,15],[0,22819,227]]")throw Error("audit");
```
