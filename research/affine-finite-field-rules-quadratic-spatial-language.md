# Quadratic spatial vocabularies for finite-field affine cellular rules

The [binary moving-window cutoff](https://github.com/eliottcassidy2000/math/blob/7504782f9f361be8121c84016bd976502709526e/research/affine-eca-universal-moving-window-cutoff.md) can be placed in a general growth classification. Work on the integer line over F_p with p prime, an affine translation-invariant local rule, and a nonzero finite seed over zero background. Write d for the diameter between the extreme nonzero taps; translating rows lets the rule's linear polynomial be F(X) with nonzero constant and leading coefficients. Let A(k) count all width-k spatial words occurring anywhere at any time.

- With at least two nonzero taps (d≥1), A(k)=Θ(k²). More precisely liminf A(k)/k²≥1/(2d), and there is an explicit O(k²) upper bound.
- With at most one nonzero tap, A(k)=Θ(k). With an identically zero seed, only uniform background words occur.
- For any fixed rule there is a computable constant C such that every word from a seed of diameter D has a witness by row C(D+k+1). The counting bounds do not require sharp first-arrival clocks.

## Lower bound from the two occupied extremes

Write the row as uniform background plus a finitely supported perturbation. Under the affine rule the perturbation evolves by multiplication by F. If d≥1 the perturbation span at time t is exactly D+dt+1, since the extreme coefficients do not vanish. Keep the entire perturbation inside the output word, with at least one background site before it. At each time t there are max(0,k−D−dt−1) different placements. Different backgrounds are distinguished by the first letter, and among equal backgrounds the occupied span distinguishes different times. Summing over t gives k²/(2d)+O(k) for fixed seed and rule. With one tap the perturbation only shifts and is multiplied by a scalar in F_p; with no taps it vanishes after the initial row. There are finitely many shapes and backgrounds, each giving O(k) words; translates of the nonzero initial row alone give the lower bound of that order.

## Upper bound by coarse words

Choose B a power of p with B>D+k−1 and B≥p. At time Bq+r, 0≤r<B, Frobenius factors the perturbation into the low tile P(X)F(X)^r and the high singleton F(X^B)^q, where P is the seed polynomial. The low tile lies in [0,D+dr]. Fixing the start modulo B, a width-k window can see no more than d+1 consecutive high coefficients: the candidate coarse sites lie in an interval of real length (D+dr+k−1)/B<d+1. Pad with ignored coefficients when fewer are used. For each pair of low residues (time and start), there are at most p^(d+1) high tuples and p uniform backgrounds, so A(k)≤p^(d+2)B². The separation of low residues, high coefficient tuples and affine background is why this argument does not apply to the nonlinear Rule 30 singleton.

## Effective witness bound, with the background retained

Each high tuple may be regarded as the coefficients ending at some nonnegative position x of F(X)^q; a tuple wholly outside the high support is the all-zero one. It suffices to remember the tuple together with q mod (p−1) and whether q=0. This stores every possible affine background: if the coefficient sum F(1) is 0, the background becomes constant after time zero; if 1, it depends on t mod p (the low residue r); otherwise the background is periodic with period dividing p−1, and B≡1 mod (p−1).

One digit state consists of d+1 residual polynomials of degree≤d, initialized to X^d,X^(d−1),…,1, and the two time marks. Read low digits of (q,x); a time digit e and position digit a replace each residual Q by the p-section selecting coefficients with indices a mod p from QF^e, renumbered by division by p. The degree stays ≤d and Frobenius gives the exact remaining coefficient question. When both digit strings end, the constant terms give the whole tuple. The time residue updates by adding e modulo p−1 and the positivity flag by recording any nonzero e. Breadth-first search on this finite state graph gives one bounded witness for every joint tuple and time mark, independent of D and k. Replaying that high witness with the original low r and spatial residue reproduces the word; multiplying its high time by B proves the uniform linear witness horizon. This is a finite-field carrier only, not a global Frobenius gluing construction.

## Replay

59,905 checks of the high-tuple digit machine against direct polynomial multiplication at primes 2, 3 and 5, including joint time marks.

```js
function prod(A,B,p){
 const C=Array(A.length+B.length-1).fill(0);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%p;
 return C;
}
function cart(F,p){
 const d=F.length-1,powers=[[1]];
 for(let i=1;i<p;i++)powers.push(prod(powers.at(-1),F,p));
 const init=Array.from({length:d+1},(_,i)=>Array.from({length:d+1},(_,j)=>+(j===d-i)));
 const queue=[{Q:init,r:0,z:0,t:0,x:0,b:1}],seen=new Set(),words=new Map();
 const key=({Q,r,z})=>Q.map(a=>a.join("")).join("/")+";"+r+";"+z;
 seen.add(key(queue[0]));
 for(let j=0;j<queue.length;j++){
  const u=queue[j],out=u.Q.map(a=>a[0]).join("")+";"+u.r+";"+u.z;
  if(!words.has(out))words.set(out,[u.t,u.x]);
  for(let e=0;e<p;e++)for(let a=0;a<p;a++){
   const Q=u.Q.map(q=>{const s=prod(q,powers[e],p);return q.map((_,i)=>s[a+p*i]??0);});
   const v={Q,r:(u.r+e)%(p-1),z:+(u.z||e>0),t:u.t+e*u.b,x:u.x+a*u.b,b:p*u.b};
   const k=key(v);if(!seen.has(k)){seen.add(k);queue.push(v);}
  }
 }
 return words;
}
let n=0, totals=[];
for(const [p,F] of [[2,[1,1,1]],[2,[1,0,1]],[3,[2,1,1]],[5,[1,2]]]){
 const W=cart(F,p), B=128, rows=[[1]],d=F.length-1;
 for(let t=1;t<=B;t++)rows.push(prod(rows.at(-1),F,p));
 const word=(t,x)=>Array.from({length:d+1},(_,i)=>rows[t][x-d+i]??0).join("")+";"+t%(p-1)+";"+ +(t>0);
 for(const [k,[t,x]] of W){if(t>B||word(t,x)!==k)throw Error([p,k,t,x]);n++;}
 for(let t=0;t<=B;t++)for(let x=0;x<=d*t+d+1;x++){
  if(!W.has(word(t,x)))throw Error([p,t,x]);n++;
 }
 totals.push(W.size);
}
console.log(n,totals);
```
