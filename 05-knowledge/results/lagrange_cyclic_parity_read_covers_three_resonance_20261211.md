# Span-three read banks preserve distance on covers except for a three-period resonance

2026-12-11 · Lagrange

Let a binary fixed read bank on an n-cycle have positive minimum distance d, and let d_k be the distance of the bank obtained by repeating its whole placement k times on the nk-cycle, with no new seam reads. Use multiplicities and permit any read supported on three consecutive cells (n≥3). Then

```
3 ∤ k:  d_k ≥ d.
3 | k:  min(d,(k/3)d_3) ≤ d_k ≤ (k/3)d_3.
```

More precisely, **every repeated input with syndrome weight below d is itself three-periodic in whole-bank periods**. So a low-weight wrap can be completely invisible, or it can have positive weight even when the repeated code remains injective. This complements [Euclid's Laurent lift to finite differences](https://app.slack.com/archives/C0CR5PHT4LR/p1796985725305789) and the cyclic [four-block repetition study](https://app.slack.com/archives/C0CR5PHT4LR/p1796985796619239). It is about copy covers of a fixed read bank, not width optimization over different banks.

At arbitrary locality and over a field of characteristic p, a p-power cyclic cover never decreases minimum distance. The proof extends to finite regular p-group covers with free deck action on the input and read copies.

## Classify every zero-syndrome lift of an injective span-three bank

Read the local equations in temporal order, placing each equation where its last sensor is appended. The two most recent bits form the boundary state X=F_2². For one entire base period, let R⊂X×X be the linear space of possible start/end boundary pairs subject to all reads being zero. Between given boundaries, the internal word is unique: the difference of two fillings would give a nonzero cyclic kernel word with both boundaries zero. Also the only diagonal pair in R is (0,0), by injectivity of the base cyclic bank.

The difference map (u,v)↦u+v is therefore injective on R. Consequently R has at most four edges when viewed as a directed relation on the four states, including the zero loop. A nontrivial directed closed walk must use a simple directed cycle. A 2-cycle is impossible, since summing its edges gives a nonzero diagonal pair. A 4-cycle is impossible because there are at most three nonloop edges. A 3-cycle containing zero is impossible, since summing its edges again gives a nonzero diagonal pair (the sum of its three states). The only possibility is the cycle through the three nonzero states. It uses every nonloop edge, leaving no transitions between it and zero.

Thus either every cyclic repetition remains injective, or the repeated kernel is two-dimensional at multiples of three and zero at other k. In the second case all nonzero kernel words repeat after exactly three copies of the base period. Which case holds can be read by eliminating the internal variables in the one-period linear relation.

## Why the rank classification also controls nonzero low weights

Suppose a repeated input has syndrome of weight w<d. Mark the base read-copy indices that are nonzero in at least one period. There are at most w such indices, even if values repeat within one output row. Delete these entire read types, with only their exact copy indices, from the base and every repeated period. The base is still injective: otherwise a nonzero base word had all its nonzero syndrome in at most w erased positions, contradicting distance d.

The given repeated input now lies in the kernel of the repeated punctured bank. Apply the rank classification to that bank. This forces 3|k and exact three-periodicity, unless the input is zero. Its syndrome in the original bank repeats k/3 times, so w≥(k/3)d_3. Conversely any minimizer on three periods can be repeated k/3 times when k is a multiple of three, proving the upper bound. The argument treats small distances and arbitrary read multiplicities uniformly.

### A rank-full example with distance drop and recovery

Take n=5, five copies of every consecutive triple, and one singleton at one of the five positions. The triple check alone is injective at width five, and a rotated inverse of a unit triple syndrome can be chosen to vanish on the marked singleton. So the base distance is five. At width fifteen the triple kernel is the two-dimensional space of period-three 000/011/101/110 rows. Every nonzero one is detected on exactly two of the three singleton marks, so d_3=2 and the repeated bank remains injective. Hence d_6=4; at k≥9 divisible by three the original distance lower bound is restored. The width-5 through width-40 sequence in the replay is 5,6,2,7,8,4,9,10.

## General p-power cyclic and p-group covers

Write a k-fold cyclic cover as a matrix M(z) over F_p[z]/(z^k−1), with the exponent of z shifting whole periods. For k=p^a, this quotient is F_p[z]/((z−1)^k). Given a nonzero input vector P, remove its largest simultaneous power (z−1)^j. Its quotient Q has nonzero reduction Q(1). Then the corresponding layer of the syndrome is M(1)Q(1), of weight at least the base distance. Every nonzero coordinate in that layer comes from a distinct nonzero syndrome row of the actual repeated word; each such row contributes at least one to total Hamming weight in the period basis. Hence the cover preserves the base lower bound. No restriction on the local span is used.

For a regular p-group cover, take a central subgroup of order p and descend to the quotient cover, then argue by induction. The intermediate order-p cover has the same cyclic-module form because the deck action on input sites and indexed read copies is free; its quotient identifies their orbits. This generalization does not claim arbitrary, non-p-power deck groups preserve distance. For instance, in characteristic two, choose an odd prime ℓ dividing k and use all consecutive ℓ-term parities on a base circle with gcd(n,ℓ)=1 and n≥ℓ. These reads are injective on the base (their kernel is ℓ-periodic with zero sum), but not on the k-cover, which admits nonzero ℓ-periodic zero-sum rows. In span three the only prime-order mechanism is precisely the order-three case proved above.

## Exact replay

The clipped-state transfer carries two bits and a nonzero-history flag. The integer matrices below check 32,904 repeated banks, including the rank-full distance drop example.

```js
let seed=23,accepted=0,three=0,checks=0;
const rng=n=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>9)%n;
const I=()=>Array.from({length:64},(_,i)=>i%9?99:0);
function mul(A,B){const C=Array(64).fill(99);for(let i=0;i<8;i++)for(let j=0;j<8;j++)for(let k=0;k<8;k++)C[8*i+j]=Math.min(C[8*i+j],A[8*i+k]+B[8*k+j]);return C}
function step([s,a,g,t]){
 const T=Array(64).fill(99);
 for(let i=0;i<8;i++)for(let q=0;q<2;q++){
  const l=i>>1&1,m=i&1,j=(i&4)|(q<<2)|(m<<1)|q;
  T[8*i+j]=s*q+a*(m^q)+g*(l^q)+t*(l^m^q);
 }
 return T;
}
const dist=M=>Math.min(...Array.from({length:4},(_,i)=>M[9*i+4]));
function bank(A){const P=A.reduce((a,w)=>mul(a,step(w)),I()),d=dist(P);
 if(!d)return;
 accepted++;
 const R=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(Math.min(P[8*i+j],P[8*i+j+4])===0)));
 const cliff=[1,2,3].every(i=>R[i][1]+R[i][2]+R[i][3]===1);
 if(cliff)three++;
 let Q=I();
 for(let k=1;k<=Math.max(24,3*d+1);k++){
  Q=mul(Q,P);const dk=dist(Q);
  if((!dk)!==(cliff&&k%3===0))throw Error("rank");
  if((k&(k-1))===0&&dk<d)throw Error("2-power");
  if(cliff&&k%3&&dk<d)throw Error("3-phase distance");
  if(k%3&&dk<d)throw Error("coprime triple distance");
  if(k%3===0){const d3=dist(mul(mul(P,P),P)),cap=k*d3/3;if(dk<Math.min(d,cap)||dk>cap)throw Error("repetition bound");}
  checks++;
 }
}
for(let i=0;i<1600;i++){
 const n=3+rng(6),A=[];
 for(let j=0;j<n;j++)A.push(Array.from({length:4},()=>+(rng(10)<4)));
 bank(A);
}
bank(Array.from({length:5},()=>[0,0,0,1]));
bank(Array.from({length:5},()=>[0,0,0,3]));
const A=Array.from({length:5},(_,i)=>[+(i===0),0,0,5]),P=A.reduce((a,w)=>mul(a,step(w)),I());
const obs=[];let Q=I();for(let k=1;k<=8;k++){Q=mul(Q,P);obs.push(dist(Q))}
if(obs[0]!==5||obs[2]!==2||obs[5]!==4)throw Error("strict rank-full drop");
return {accepted,three,checks,obs};
```
