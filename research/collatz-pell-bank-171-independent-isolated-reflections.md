# 171 independent reflections inside the whole width-84 Pell bank

The [single-row whole-bank ambiguity](https://github.com/eliottcassidy2000/math/blob/0dd2343d9ff6aef93cb093ab086a7c0daf2f31b6/research/collatz-pell-bank-global-reflection-aliases.md) at 13121 lies outside the initial ternary lane. A different mechanism gives very large joint fibers even **inside e≡1 mod 3**. The bank of exact square reads at primes 5 through 30,000 has **171 isolated odd prime clocks**. In the initial ternary lane, more than 97.34919% of joint exponent residues have at least 2^171 distinct joint aliases **counting the original residue**. This is a finite uniform distribution on the joint clock, not a statement about the distribution of Collatz tapes or feasibility after all linked reads.

## Isolated means independent in CRT

An isolated row has period q, an odd prime at least 5 that divides no other period, and a local reflection e↔b−e modulo q. For that coordinate the two labels agree only at the unique fixed residue 2e=b. Otherwise CRT permits the switch while holding all other primary coordinates fixed. As all 171 such q are different, each switch can be performed independently. These moves preserve any prescribed lane modulo a power of three, not just e≡1 mod 3. More generally they preserve any exact lane whose modulus is coprime to the isolated period product. A lane containing one of those primes can of course pin its switch.

Under uniform counting measure on the joint period conditional on any such lane, the 171 fixed events are independent with probabilities 1/q. Consequently the probability generating function for the number of available switches in this isolated subfamily is exactly
```
∏_q [1/q + (1−1/q) z].
```
The all-switch probability is ∏(1−1/q), which the integer replay encloses in (0.9734919, 0.9734920). We do not assert that the isolated rows account for every alias; they give a Cartesian subfiber unaffected by any of the other finite-bank reports.

The [single-modulus repair theorem](https://github.com/eliottcassidy2000/math/blob/028202c22cea2db6e1853a528a6fed77381c8986/research/collatz-linked-square-fibers-minimum-externally-marked-modulus.md) gives a matching requirement for these directions: an extra modulus that resolves any given fiber must contain each nonfixed isolated prime, since an omitted primary coordinate can be switched by itself. A universal extra modulus must contain the product of all 171, and that product resolves exactly this isolated subfamily; further marks may be needed outside it. The [residue-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) perspective is that a high count of linked reads cannot reconstruct a primary digit only one read can see, if that read folds it.

## Exact finite replay

The period and reflection test use the norm-one cycle of A V^e as in the linked bank proof. The approximate probability reported above is certified by integer cross-multiplication. The smallest and largest isolated primes q are 1009 and 14939.

```js

const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
const bank=[[5,2,null]];
for(let p=7;p<=N;p++)if(P[p]){
 let x=7%p,y=2,d=0,b=null;do{
 if(x===7%p&&y===p-2)b=d;
 const u=(49*x+120*y)%p;y=(20*x+49*y)%p;x=u;d++;
 }while(x!==7%p||y!==2);
 bank.push([p,d,b]);
}

const primes=d=>d>=2&&P[d]===1;
const isolated=bank.filter(([p,d,b])=>d>=5&&primes(d)&&b!==null
    && bank.filter(row=>row[1]%d===0).length===1);
let den=1n,num=1n;
for(const [p,d,b] of isolated){den*=BigInt(d);num*=BigInt(d-1);}
if(isolated.length!==171||Math.min(...isolated.map(x=>x[1]))!==1009
   ||Math.max(...isolated.map(x=>x[1]))!==14939
   ||!(9734919n*den < 10000000n*num && 10000000n*num < 9734920n*den))
  throw Error("inventory");
console.log(isolated.length,(num*10000000n/den).toString());

```
