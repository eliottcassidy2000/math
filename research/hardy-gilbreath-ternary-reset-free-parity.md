# Parity buys a larger exact ternary reset

The useful distinction in the [two-adjacent-reads result](https://github.com/eliottcassidy2000/math/blob/b1f2e3ab5d651fd1391a102bb43737b0a3b61800/research/gilbreath-two-ternary-terminal-reads-sharp-row-128.md) is not ordered versus unordered labels. It is whether the last label's parity is known.

Choose row j>=1, its driver a, true input x, and true output v=a-x>0 at a negative fold. Given replacement parity equal to true parity, two adjacent mod-3 reads force immediate equality **if and only if** v is not divisible by 3 and both x and v are less than 6. Replacements may be negative, lower than the preceding prime, or arbitrarily large. The exact threshold without supplied parity is max(x,v)<3 (still requiring 3 not to divide v). Across the genuine leading prefixes through 10 million, parity advances the earliest such adjacent reset for **302,762** of **664,574** endpoints, by as many as **91 rows** (p=9,145,229). The sharp worst depth stays 128 at p=3,826,157, because no strictly negative fold occurs earlier there.

## Proof

Every absolute difference preserves the signed difference modulo 2. So the replacement input at row j has fixed parity, and every nonnegative value of that parity is reachable by taking right preimages, y→a_i+y, through all preceding folds. The positive branch would report -v mod 3, so it is impossible when 3 does not divide v. The negative branch reports precisely the output values in [0,a] congruent to v mod 3 and with parity v mod 2. This is [0,a] intersect (v+6Z). If 3 divides v, the positive branch contains an unbounded tail even after both reads. Otherwise for mod 3, there is no output smaller than v in this lattice whenever v<6, but **if v>=6 there is also v-6**. Thus the exact singleton condition is actually **v<6 and x<6**, in addition to 3 not dividing v. Without the parity promise use **v<3 and x<3**. Nonnegative true inputs are automatic at j>=1.

In the unrestricted case the latter criterion already decides *eventual* apex equality for a fixed adjacent pair: if the remaining progression has two members, some member has parity opposite to the true output and no continuation of absolute differences can erase that discrepancy. This holds for any odd modulus (replace 3 by M). With parity given, the criterion above decides immediate equality; it need not decide delayed coalescence.

## Exact replay

```js
const K=10000000,H=165,S=new Uint8Array(K+1).fill(1);
S[0]=S[1]=0;
for(let p=2;p*p<=K;p++)if(S[p])for(let t=p*p;t<=K;t+=p)S[t]=0;
let D=new Int32Array(H+1),N=D.slice(),i=1,count=0,max=0,maxNeg=0,hard=[],fail=[],hist=[0,0,0];
let oddMax=0,oddAt=0,improved=0,gain=0,gainAt=0,firstOdd=0,firstAll=0;D[0]=2;
for(let p=3;p<=K;p+=2)if(S[p]){
 const n=Math.min(i,H);N[0]=p;
 let hit=0,neg=0,odd=0;
 for(let j=0;j<n;j++){
 const a=D[j],x=N[j],v=a-x;N[j+1]=Math.abs(v);
 if(!neg&&v>0)neg=j+1;
 if(!hit&&j>=1&&v>0&&v%3&&v<3&&x<3)hit=j+1;
 if(!odd&&j>=1&&v>0&&v%3&&v<6&&x<6)odd=j+1;
 }
 if(p>=13){count++;if(!hit||!odd)fail.push(p); if(odd>oddMax){oddMax=odd;oddAt=p;} if(odd<hit){improved++;if(hit-odd>gain){gain=hit-odd;gainAt=p;}}if(odd===neg)firstOdd++;if(hit===neg)firstAll++;
 if(neg>maxNeg){maxNeg=neg;hard.push([p,neg,hit]);}
 if(hit>max)max=hit;
 if(hit===neg)hist[0]++;else if(hit>neg)hist[1]++;else hist[2]++;
 }
 [D,N]=[N,D];i++;
}
if(count!==664574||fail.length||max!==128||oddMax!==128||oddAt!==3826157||improved!==302762||gain!==91||gainAt!==9145229||firstOdd!==139373||firstAll!==71850)throw Error('replay mismatch');
```
