# Exact first-drop law for the full 14-odd Pell family

On the [four marked 14-odd rays with a 22-step square rival](https://github.com/eliottcassidy2000/math/blob/3b5e8ce5117bd70b12c0ddb7b0116b704fb53f37/research/collatz-fourteen-odd-sharp-22-all-rays-square-triangle-veto.md), the two cooling branches have a **single survival crossover at shortcut 43**. The three-halving branch can first drop at **24**, versus **26** for the two-halving branch. The two-halving branch has larger survivor fraction at times 24–42; from 43 onward the three-halving branch has strictly larger survivor fraction. This holds for the limiting distribution over marked Pell exponents (equivalently, relative logarithmic seed counts), not for arbitrary positive seeds. Both branches admit all the same possible first-drop times from 26 onward, namely the Beatty jumps of floor(t·log₃2).

This is the whole-family version of [unbounded finite waits after a chosen bridge](https://github.com/eliottcassidy2000/math/blob/c3c48717b9634ffb3fa54e4bc4745b7ef3d978af/research/collatz-fourteen-odd-double-square-both-branches-unbounded-finite-first-drop.md). It is not a statement about the probability of finding a fresh join; survival only bounds the opportunity for a later pre-drop join.

## From the Pell exponent to a finite mixture

The chord root c on each marked ray visits all binary residues uniformly: the stride changes its j-th bit and retains its lower bits, as in the cited bridge proof. The seed is
```
n = 2^14 (4c²+5)/4848505 − 1 .
```
Let j=v₂(c). Conditional on j, the normalized root c/2^j is uniform odd. Its square is uniform on 1 mod 8: modulo 2^l every unit square in that class has four roots for l≥3. Hence the initial seed is uniform on a **single class modulo 2^(2j+19)**, represented by c=2^j. This pins exactly h=2j+19 parity bits, after which the parity bits are fair and independent on that class, since the shortcut sends each h-bit cylinder affinely onto the full 2-adic line.

The j=0 component is the three-halving branch. Conditional on the two-halving branch, each j≥1 contributes weight 2^(−j). For j≥26, all parity words agree at least through step 67 with c=0, because the seed difference has valuation 16+2j≥68. That tail contributes weight 2^(−25), with drop at step 67. Among j=1 through 25, the only strata dropping before the full fair register is exposed are
```
j                 20   23   24   25
first drop        58   65   65   69
```
The rest attach the fair walk at their own (h, cumulative odd count).

A first coefficient crossing at step t means 3^s<2^t after s odds. If a prefix slope is larger than one, the actual height is above the seed because the shortcut carry is nonnegative. At the first smaller slope it is below on all sufficiently large lifts of the fixed word, so the distribution is exact in the large-exponent limit at every fixed horizon.

## Exact clock and crossover

For the earliest exposed state (h,s) is (19,15) in the three-halving branch and (21,16) in the two-halving branch. Taking only even steps after exposure gives first drops 24 and 26. Other two-halving strata cannot drop earlier, as the fixed-prefix replay shows. For any later Beatty jump, the unique odd count s' with 2^(t−1)<3^s'<2^t is attainable by putting the needed new odd moves first, then using only halvings through t. This gives both absolute clocks from time 26, not just unboundedness.

For the fractions, evolve a fair walk in the accumulated odd count, killing it when 3^s<2^t. Before exposure, charge the fixed component exactly. Example survivor fractions:
```
time       two-halving       three-halving
24         1                 0.96875
34         0.68103027        0.63345337
50         0.24658320        0.25755937
69         0.08238830        0.09227048
201        0.00019513        0.00024347
```
The exact finite replay through step 69 also checks **every upper-tail inequality in accumulated odd count** at step 69: the three-halving law dominates the two-halving law, with first-drop histories treated as absorbed. By then all possible components have either dropped or entered their uniform register. The future transition is monotone under coupling by the same parity bits, including killing, so the order holds forever. Strict total survival difference propagates since there is positive chance of an all-odd continuation from even the lowest surviving state.

```js
const H=201, p2=Array.from({length:H+100},(_,i)=>2n**BigInt(i)),
 p3=Array.from({length:H+1},(_,i)=>3n**BigInt(i));
function inv(a,m){let b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return (u%m+m)%m;}
function word(c,h){
 const M=p2[h],u=(4n*c*c+5n)*inv(4848505n,M)%M;
 let n=(16384n*u+M-1n)%M,s=0,d=0;
 for(let i=1;i<=h;i++){
   const b=n%2n;s+=Number(b);n=b?(3n*n+1n)/2n:n/2n;
   if(!d&&p3[s]<p2[i])d=i;
 }
 return [s,d];
}
const C=Array.from({length:26},(_,j)=>[j,2*j+19,...word(1n<<BigInt(j),2*j+19)]);
if(word(0n,67)[1]!==67||JSON.stringify(C.filter(r=>r[3]).map(r=>[r[0],r[3]]))!=="[[20,58],[23,65],[24,65],[25,69]]")throw Error("strata");
const A=Array.from({length:H+1},()=>Array(H+1).fill(0n)),
      B=Array.from({length:H+1},()=>Array(H+1).fill(0n));
for(const [j,h,s,d] of C)if(!d)(j?B:A)[h][s]+=p2[h-j];
for(let t=1,s0=0;t<=H;t++){
 while(p3[s0]<p2[t])s0++;
 for(const X of [A,B])for(let s=s0;s<=t;s++)X[t][s]+=X[t-1][s]+(s?X[t-1][s-1]:0n);
}
const sum=a=>a.reduce((x,y)=>x+y,0n);
function S(t,b){
 let z=sum((b?B:A)[t])<<30n;
 for(const [j,h,s,d] of C)if((b?j>0:j===0)&&(d?t<d:t<h))z+=p2[t+30-j];
 if(b&&t<67)z+=p2[t+5];
 return z;
}
for(let t=0;t<=69;t++){
 const sign=S(t,1)>S(t,0)?1:S(t,1)<S(t,0)?-1:0;
 if(sign!==(t<24?0:t<43?1:-1))throw Error("crossover");
}
let a=0n,b=0n;
for(let s=69;s>=0;s--){a+=A[69][s];b+=B[69][s];if(a<b)throw Error("tail domination");}
if(a<=b)throw Error("strict tail");
```

The model separates entrance strata from an already chosen bridge. See the [20-odd crossover](https://github.com/eliottcassidy2000/math/blob/bfbbfa38365d58d424b0c05eb37b582f9998cea6/research/collatz-twenty-odd-pell-shared-drop-clock-and-survival-crossover.md), the [first-join versus first-drop frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md), and the [shared-root phase archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md). The square at the chord and the square rival are retained on the same Pell phase throughout.
