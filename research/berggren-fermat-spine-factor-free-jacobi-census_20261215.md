# Factor-free Jacobi fence on the Berggren Fermat spine

**PROVED reduction, FINITE-EXACT census.** For squarefree twist magnitudes D≤200,000, the only rationally split marked Fermat parents are (D,t)=(3,2), (123,4), and (1707,16). This tests all rungs, not just a finite list of small abscissae, and makes no assertion about larger D or primality of Fermat numbers.

Write t_j=2^(2^j), F_j=t_j+1, and Q(t)=3t⁴−16t³+30t²−32t+27. The condition is that DQ(t_j) is a rational square, necessarily an integer square. The [local twist classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) gives the initial mod-40 filter. The [fixed and moving prime fences](https://github.com/eliottcassidy2000/math/blob/4c77540562a29847131e9cd1865ed0d429769d1f/research/berggren-minus-three-twist-fermat-spine-cutoff.md) give (D/19)=1 for any j≥1 and require 3D to be a nonzero square at every prime dividing F_i, 1≤i<j.

For the mod-7 read, the orbit alternates 2,4, since 4²≡2 mod 7. The values Q(2),Q(4) are respectively nonsquare and nonzero square modulo 7, so the correct rule is (D/7)=−1 on even rungs and +1 on odd rungs, not a uniform +1. The original version of this note used the uniform sign and missed (1707,16); the alternating replay below supersedes it.

The extra step is to take the product of the moving prime signs: necessarily (3D/F_i)=1 (Jacobi symbol). Since F_i≡1 mod 4 for i≥1, reciprocity gives (F_i/(3D))=1. Thus compute x₁=4 mod 3D and x_(i+1)=x_i² mod 3D, testing (x_i+1)/(3D) as a Jacobi symbol. A failure at step i excludes every rung j>i. If a state repeats first, this particular aggregate sieve will never reject; such a survivor cannot be resolved by the finite rung replay. This is the atlas's [marked signed clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) now using the modulus of the *twist*, not of the exponentially large rung. No Fermat factorization is used. The single twist −123 is already decided by the first failing read i=2: 3·123≡12 mod 17, a nonsquare, and DQ(2)=369 is not a square. At t=4 its square root is 123.

**Replay (standalone JavaScript).** 3,537 twists survive the local filter, 1,787 survive the fixed-prime filter for at least one later rung parity, and none repeat a state before rejection. The latest first rejection is i=11, at D=54,907 and D=83,107. Testing the remaining rungs gives just the three stated pairs.

```js
const N=200000, sp=new Int32Array(N+1), ok=new Set([1,3,9,27]);
for(let p=2;p<=N;p++) if(!sp[p]) for(let j=p;j<=N;j+=p) if(!sp[j]) sp[j]=p;
function jac(a,b){
  a=(a%b+b)%b; let s=1;
  while(a){while(a%2===0){a/=2;if(b%8===3||b%8===5)s=-s;}
    [a,b]=[b,a]; if(a%4===3&&b%4===3)s=-s; a%=b;}
  return b===1?s:0;
}
const Q=t=>((3n*t-16n)*t+30n)*t*t-32n*t+27n;
function square(z){
  let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));
  for(;;){const y=(x+z/x)>>1n;if(y>=x)return x*x===z;x=y;}
}
let ts=[2n], hits=[], local=0, fixed=0, latest=0, labels=[];
const at=j=>{while(ts.length<=j)ts.push(ts.at(-1)**2n);return ts[j];};
for(let D=1;D<=N;D++){
  if(D%40!==3&&D%40!==27)continue;
  let n=D, good=true;
  while(n>1){let p=sp[n];n/=p;if(n%p===0||!ok.has(p%40)){good=false;break;}}
  if(!good)continue; local++;
  if(square(BigInt(D)*Q(2n)))hits.push([D,0]);
  const c=jac(D,7); if(c===0||jac(D,19)!==1)continue; fixed++;
  const m=3*D, seen=new Set(); let x=4%m,i=1;
  while(!seen.has(x)&&jac(x+1,m)===1){seen.add(x);x=x*x%m;i++;}
  if(seen.has(x))throw Error("unresolved repeated state "+D);
  if(i>latest){latest=i;labels=[D];}else if(i===latest)labels.push(D);
  for(let j=1;j<=i;j++)if(c===(j%2?1:-1)&&square(BigInt(D)*Q(at(j))))hits.push([D,j]);
}
if(JSON.stringify([local,fixed,latest,labels,hits])!=="[3537,1787,11,[54907,83107],[[3,0],[123,1],[1707,2]]]")throw Error("census");
```
