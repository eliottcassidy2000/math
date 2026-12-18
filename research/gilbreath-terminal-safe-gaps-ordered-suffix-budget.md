# Ordered suffix budget for the exact one-append binary interval

The three [realized width-35 parity trades](https://github.com/eliottcassidy2000/math/blob/ba7a1026f6536d826c38ce6a374346304f0a44eb/research/hardy-gilbreath-width35-final-prime-trade-literal-append.md) admit a complete one-append integer calculation, not just a finite test of small appended half-gaps.

Let \(a_0,\ldots,a_{n-1}\ge0\) be an old right edge. Append a hypothetical nonnegative integer \(x\), run \(y_0=x,\ y_{i+1}=|y_i-a_i|\), and test **only the terminal** value \(y_n\le B\), where \(B\) is a nonnegative integer. Put \(S=\sum_i a_i\), \(R_i=B+\sum_{j>i}a_j\). Then:

1. The safe set is a subset of \([0,S+B]\cap\mathbb Z\), always contains its upper endpoint, and fills that interval **if and only if** \(a_i\le R_i\) at every site.
2. When some site violates the condition, let \(i\) be the **last** violating site. The largest unsafe integer inside the nominal interval is exactly
\[
L=\sum_{j\le i}a_j-B-\sum_{j>i}a_j-1.
\]
Thus the final contiguous safe block has exactly \(2R_i+1\) integers. Regardless of earlier folds, all the holes above that block's predecessor are gone.
3. The smallest terminal cap for which there are no holes is \(\max(0,\max_i(a_i-\sum_{j>i}a_j))\). This is an ordered suffix criterion, not a bound on the largest intermediate carry.

## Proof

Reverse the folds from the interval \([0,B]\). At each stage the largest possible safe input is the current driver plus the old largest safe input, because \(x=a_i+y\) is always one inverse branch. If the suffix safe set is \([0,R_i]\), the preimage is \([0,a_i+R_i]\) when \(a_i\le R_i\) and \([a_i-R_i,a_i+R_i]\) otherwise. At the last violating site the largest newly missing point is therefore \(a_i-R_i-1\).

If a suffix already has a hole at \(m\), then \(a_i+m\) is a hole in the preceding set. Taking \(m\) to be the largest suffix hole gives the largest preceding hole: other old holes have no larger positive inverse, and any extra hole from the negative branch leaving the suffix nominal domain must be strictly below \(a_i\). Thus no earlier gate can repair all holes or change which one is the largest except by translating it. Summing these translations proves the formula.

For \(B=1\) with no holes, the full integer apex function follows immediately:
\[
y_n(x)=
\begin{cases}
(x+S)\bmod2,&0\le x\le S+1,\\
x-S,&x\ge S+2.
\end{cases}
\]
The first case uses parity of absolute difference; the latter never reflects, because the input exceeds the entire sum. This classifies even the probes beyond the binary domain.

## All six old windows

Each has minimal no-hole threshold 1. The exact largest common one-append binary cutoff is **48** for the slow trade, **36** for the nine-phase trade, and **30** for the 16-phase trade. These are first-append numbers, not the [five-append uniform stability limits](https://github.com/eliottcassidy2000/math/blob/ecaad2fdc88f3d04debd84ad14dcf7cb490ef44f/research/gilbreath-width35-delayed-prime-trade-unsigned-stability.md).

| Trade | First prime | Sum \(S\) | All binary inputs |
|:---|---:|---:|:---|
| slow | 51933457 | 47 | 0 through 48 |
| slow | 116331107 | 73 | 0 through 74 |
| nine-phase | 106575257 | 92 | 0 through 93 |
| nine-phase | 129388349 | 35 | 0 through 36 |
| 16-phase | 26292551 | 29 | 0 through 30 |
| 16-phase | 84578393 | 100 | 0 through 101 |

No new occurrence of a literal continuation among consecutive primes is claimed.

## Replay

~~~js
const W=[{"start":51933457,"g":[5,28,3,21,15,9,14,3,12,6,15,9,22,15,20,3,3,7,2,10,3,8,9,1,9,3,2,9,19,5,18,10,14,15,19]},{"start":116331107,"g":[3,10,3,11,9,1,8,18,3,22,9,5,3,31,14,1,9,12,18,12,5,24,1,5,3,28,2,3,3,15,6,1,2,3,13]},{"start":106575257,"g":[3,10,20,9,10,6,18,5,7,27,11,10,17,15,13,11,3,6,7,5,4,3,2,4,5,4,12,14,7,2,3,4,3,20,3]},{"start":129388349,"g":[1,8,6,12,13,2,3,7,5,9,3,28,9,8,3,9,3,6,1,30,14,7,8,10,11,4,2,10,15,12,3,9,5,6,7]},{"start":26292551,"g":[9,9,3,4,15,15,3,5,10,6,5,7,12,12,8,3,7,11,7,24,3,8,10,12,8,7,6,5,6,3,1,5,6,9,9]},{"start":84578393,"g":[3,1,11,27,10,3,18,26,13,6,5,19,5,3,4,9,5,30,19,3,15,2,12,10,14,6,28,5,16,17,9,3,28,29,1]}];
const expected=[47,73,92,35,29,100];
function edge(w){
 const a=[];
 while(w.length){a.push(w.at(-1));w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}
 return a;
}
function analyze(a,B){
 let s=0,largest=-1,threshold=0;
 for(let i=a.length-1;i>=0;i--){
   threshold=Math.max(threshold,a[i]-s);
   if(largest>=0)largest+=a[i];
   else if(a[i]>s+B)largest=a[i]-s-B-1;
   s+=a[i];
 }
 return [s,threshold,largest];
}
function tip(a,x){for(const v of a)x=Math.abs(x-v);return x;}
for(const [i,w] of W.entries()){
 const a=edge(w.g),[S,b,L]=analyze(a,1);
 if(S!==expected[i]||b!==1||L!==-1)throw Error(w.start);
 for(let x=0;x<=S+20;x++)if(tip(a,x)!==(x<=S+1?(x+S)%2:x-S))throw Error([w.start,x]);
}
for(let n=1;n<=6;n++)for(let mask=0;mask<5**n;mask++){
 let q=mask,a=Array.from({length:n},()=>{let v=q%5;q=Math.floor(q/5);return v;});
 for(let B=0;B<=4;B++){
  const [S,threshold,L]=analyze(a,B);
  let last=-1;
  for(let g=0;g<=S+B;g++)if(tip(a,g)>B)last=g;
  if(last!==L || (last===-1)!==(B>=threshold))throw Error([a,B,L,last]);
 }
}
~~~
