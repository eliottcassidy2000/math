# The mod-three depth-one tape is a triple-run projection

[The raw parity scan through 50 million](https://github.com/eliottcassidy2000/each-problem/blob/3a247f67ff34da51d507491e9659bf8491e49e9a/gilbreath/prime-half-gap-low-density-clumps-to-fifty-million.md) found 779 deficient windows, versus about 1,184 from a matched IID bit density. The same prime data expose a different effect in the *first folded row* mod 3: a mark there is not a primitive symbol. It is an exact OR of two overlapping source marks.

Let p_i start at prime 3, put g_i=(p_(i+1)−p_i)/2, and write G_(h,i) for the row h of absolute differences of g. For odd q, q divides G_(1,i) iff
```
p_i + p_(i+2) ≡ 2 p_(i+1) mod q.
```
Indeed |g_(i+1)−g_i| vanishes mod q exactly when the signed difference does, and 2 is a unit. Beyond prime 3, all residues mod 3 are in {1,2}, so a triple satisfying this relation must be constant: a nonconstant three-term progression uses all three classes. The first triple (3,5,7) is the sole exception here: its residues (0,2,1) are a nonconstant progression. Consequently after dropping that triple, if X_i=[3 does not divide g_i], the depth-one mark is exactly X_i OR X_(i+1). A 32-window with at most 13 marks requires at least 19 adjacent zero pairs in the source. Applying an independent symbol model *after* this projection forgets the overlapping addresses.

## Finite sieve and negative controls

Take all consecutive primes from 3 through 50,000,000 and scan fully supported width-32 windows. A mark means nonzero mod q; thresholds are 8, 13 and 17 for q=2,3,5 respectively. An anchor is a deficient window whose immediately preceding cell is marked. The fitted IID comparator uses the empirical one-site mark frequency of that same row; the fitted first-order Markov comparator uses the four ordered pair counts of that same row. Neither fit is used as a proof. Selected rows:
```
row q   observed  anchors   IID mean   one-step Markov mean
 0  2        779      430    1183.75               767.73
 1  2       9095     4524    7365.78              8565.40
 2  2      16445     7924   14234.63             13270.25
 1  3        143      111       0.74               404.45
 1  5         45       39     522.22               235.27
32  2      13529     6644   13175.90             13291.62
64  2      13179     6537   13210.94             13263.74
```
At depth 1 mod 3 the observed transition counts (00,01,10,11) are (220612,323917,323916,2132685). Moving the fit upstream does not itself repair the discrepancy: a fitted IID source X and exact OR predict 5,763.48 deficient windows, whereas a fitted first-order Markov source X and exact OR predict 2,847.39. Compute these with a two-state chain, charging one to the count on each transition except 0→0. The prediction uses the stationary source fit; the single exceptional first triple does not affect the observed count, which the replay checks.

The different results from the three reduced models show why agreement on the histogram, one-step persistence, or even the exact local projection need not reproduce an observed finite rare-event rate. They do **not** bound the longest run uniformly. For general odd q, the genuine local observer is the arithmetic-progression test, not the OR. Repeating this at the next fold modulo an odd prime needs additional signs (absolute values can change the residue by a negation); the mod-3 OR is not a depth recurrence.

## Sieve replay

```js
const N=50000000,M=new Uint8Array((N>>1)+1),P=[3];
for(let p=3;p*p<=N;p+=2)if(!M[p>>1])
  for(let x=p*p;x<=N;x+=2*p)M[x>>1]=1;
for(let p=5;p<=N;p+=2)if(!M[p>>1])P.push(p);
const A=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2);
if(P.length!==3001133 || A.length!==3001132)throw Error("prime count");
function scan(A,n,q,e){
  const X=Array.from({length:32},(_,i)=>+(A[i]%q!==0));
  let c=X.reduce((s,t)=>s+t,0),h=0,y=0;
  for(let i=0;i+32<=n;i++){
    if(i)c+=+(A[i+31]%q!==0)- +(A[i-1]%q!==0);
    if(c<=e){h++;if(i&&A[i-1]%q)y++;}
  }
  return [h,y];
}
for(let d=0;d<=64;d++){
  const n=A.length-d;
  if(d===0||d===1||d===2||d===32||d===64)
    for(let q of (d===1?[2,3,5]:[2]))
      console.log(d,q,...scan(A,n,q,q===2?8:q===3?13:17));
  if(d===0){
    let bad=0,check=0,b=0;
    for(let i=0;i+1<n;i++){
      const u=+(Math.abs(A[i+1]-A[i])%3!==0);
      const v=+(A[i]%3!==0 || A[i+1]%3!==0);
      if(u!==v){bad++;if(i!==0)throw Error("projection");}
      if(i<32)b+=v;
    }
    for(let i=0;i+33<=n;i++){
      if(i)b+=+(A[i+31]%3!==0||A[i+32]%3!==0)
              - +(A[i-1]%3!==0||A[i]%3!==0);
      if(b<=13)check++;
    }
    if(bad!==1||check!==143)throw Error("projection census");
  }
  for(let i=0;i+1<n;i++)A[i]=Math.abs(A[i+1]-A[i]);
}
```

## Exact long-run reduction and an unconditional obstruction

For any odd prime q, L successive row-one multiples of q are equivalent to an arithmetic progression of L+2 consecutive prime residues mod q. Beyond prime q, once L≥q−2 that progression must be constant: any nonzero step modulo q visits zero in its first q terms. This threshold is sharp as a statement about the residue alphabet alone: take the nonzero word 1,2,…,q−1, of length q−1 and with nonzero step. No claim is made that this full word occurs on consecutive primes. Thus for long enough runs the odd-modulus question at row one is exactly an upper-bound question for strings of congruent consecutive primes, not merely implied by it.

A fixed numerical ceiling on these run lengths is impossible. [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) gives arbitrarily long strings of consecutive primes in a reduced residue class mod 2q for any q≥2. In a string of L+h+1 such primes, the L+h half-gaps are multiples of q and the next h absolute-difference steps each shorten the block by one without breaking divisibility. Thus for every fixed depth h and every L, the actual row h contains L consecutive multiples of q, including all-even half-gap parity when q=2. A useful uniform conjecture must allow the ceiling to grow with the prime location (or use an anchored/marked restriction); these packets do not themselves contradict the conjecture at the prime-2 wall.
