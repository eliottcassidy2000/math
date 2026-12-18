# Unequal moduli buy an exact reset at the first negative Gilbreath gate

The [two-ternary-read result](https://github.com/eliottcassidy2000/math/blob/88c294913f04ed07f202250578aa4218d06816cd/research/gilbreath-two-ternary-terminal-reads-sharp-row-128.md) waits for a suitable small fold. If the priority is to stop at the *first* genuinely negative fold, two **unequal** moduli give a sharper alphabet-cost tradeoff. This applies to arbitrary integer terminal replacements, not merely larger labels.

Suppose the driver is a, the true incoming value x=a−v>=0, and the true output is v>0. Read the incoming value modulo A and the outgoing one modulo B, with A,B>=2. Let g=gcd(A,B), L=lcm(A,B). After at least one prior fold every nonnegative gate input can be realized by an integer terminal replacement (repeatedly take the positive preimage). Then the pair of reads resets to the exact output if and only if

    g does not divide 2v, and L > max(x,v).

On the wrong branch a nonnegative outgoing value y must satisfy y≡−v (mod A) and y≡v (mod B). It is impossible exactly when g does not divide 2v. Otherwise CRT gives arbitrarily large counterexamples. On the correct branch y lies in [0,a] and y≡v mod L, so uniqueness is exactly the displayed strict inequality. No other inference uses an earlier sign read.

For a common modulus at a leading prime's first negative fold, x and v are both even. The least modulus is max(x,v)+1 (it is odd and greater than v, so cannot divide 2v). To minimize the product A·B instead, fix g. The least possible L is the first multiple of g strictly above max(x,v); the pair (g,L) realizes both prescribed gcd and lcm. Since A·B=gL, search g>=3 not dividing 2v and stop once g² exceeds the current best. This product measures the size of the two-read output alphabet, not adaptive bit depth.

## Census through ten million

The exact trace gives 664,574 endpoints starting at prime 13. The largest least **common** modulus is 149 (for example at p=4652513, with x=6, v=148). This same gate uses moduli 3 and 150 for a product of 450, rather than 149². The largest **optimal unequal-modulus product** is 882, at p=5826133 with x=6, v=120, using 7 and 126 instead of 121². These gates are into row 2. The separate latest-row fence at 3826157 remains row 128: no finite residue-bank alphabet can reset before its first negative gate. At 3826177, waiting for two adjacent mod-3 reads delays the reset from row 2 to row 126. The comparison is about the earliest exact gate reset, not about later coalescence when the initial residue is supplied for free.

This is a concrete CRT version of the archive's [localized observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md), [exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md), and [common error certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md): the gcd rejects one branch while the lcm sizes the arithmetic interval on the other. It does not prove the true apices equal one, nor bound an infinite prime run.

## Exact streaming replay

```js
const K=10000000,H=128,S=new Uint8Array(K+1);for(let p=2;p*p<=K;p++)if(!S[p])for(let t=p*p;t<=K;t+=p)S[t]=1;
let D=new Int32Array(H+1),N=D.slice(),i=1,count=0,delayed=0,delay=0,by=[],worst=null,worstDelay=null,hist=new Int32Array(512), productWorst=null, witness465=null;
D[0]=2;
for(let p=3;p<=K;p+=2)if(!S[p]){
 const n=Math.min(i,H);N[0]=p;
 let first=0,first3=0,M=0,before=0,after=0;
 for(let j=0;j<n;j++){
  const a=D[j],x=N[j],v=a-x;N[j+1]=Math.abs(v);
  if(j>=1&&!first&&v>0){
    first=j+1;before=x;after=v;
    M=Math.max(3,x+1,v+1);while((2*v)%M===0)M++;
  }
  if(j>=1&&!first3&&(v===1||v===2)&&a<v+3)first3=j+1;
 }
 if(p>=13){
  if(!first||!first3)throw Error(p);
  count++;hist[M]++;
  let C=M*M,bestg=M,bestL=M;
  for(let g=3;g*g<=C;g++){if((2*after)%g===0)continue;const L=g*(Math.floor(Math.max(before,after)/g)+1);if(g*L<C){C=g*L;bestg=g;bestL=L;}}
  if(!productWorst||C>productWorst[0])productWorst=[C,p,first,before,after,bestg,bestL];
  if(p===4652513)witness465=[C,p,first,before,after,bestg,bestL];
  if(!worst||M>worst[0])worst=[M,p,first,before,after,first3];
  if(M!==3)delayed++;if(first3>first){if(first3-first>delay){delay=first3-first;worstDelay=[p,first,first3,M];}}
 }
 [D,N]=[N,D]; i++;
}
if(count!==664574||String(worst)!=="149,4652513,2,6,148,25"||
   String(productWorst)!=="882,5826133,2,6,120,7,126"||
   String(witness465)!=="450,4652513,2,6,148,3,150"||delay!==124)
 throw Error("census");
```
