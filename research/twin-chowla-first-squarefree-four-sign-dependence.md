# First octave quartets that survive the squarefree gate

The [primitive trades theorem](https://github.com/eliottcassidy2000/math/blob/502640bf90459bae6f941722749dc16a525d9ae6/research/twin-mobius-squarefree-gates-preserve-fourpoint-trades.md) gives infinitely many witnesses in each fixed named root. Applying the exact [first-trade census](https://github.com/eliottcassidy2000/math/blob/fe70acf2ef909d718a05a5efbab38b58a569e561/research/twin-chowla-random-squareclass-first-fourth-moment-dependence.md) with both Möbius gates retained gives these finite minima (ordered by largest start in an octave):
```
any root:             253, 319, 321, 435       square root 11410832565
nontrivial same root: 2065, 2191, 3655, 4069   square root 67386257605485
```
The square roots are of the product of the four n(n+2) values. All eight endpoints in either list are squarefree (repetitions across different pairs are allowed). The second quartet is in root 1 modulo 3; the first has no common modulus >1. In particular the first named-root dependence of the unrestricted sign model, with terminal start 361, disappears with the primitive gate, even though the gate does not remove fourth-order dependence in general.

The exact replay only inserts starts with both endpoints squarefree. It computes the squareclass of each product as a prime-parity bitset. Equal pair XORs with four distinct starts give a square exactly; the octave and root checks agree with the earlier census. The search through terminal start 4069 certifies minimality.

```js
const N=4069, bits=new Map(), parity=[0n,0n], squarefree=[false,true];
for(let n=2;n<=N+2;n++){
  let p=2;while(p*p<=n&&n%p)p++;
  if(p*p>n)p=n;
  if(!bits.has(p))bits.set(p,1n<<BigInt(bits.size));
  parity[n]=parity[n/p]^bits.get(p);
  squarefree[n]=n/p%p!==0&&squarefree[n/p];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const A=[], P=new Map();let first=null, root=null;
for(let n=1;n<=N;n+=2){
  if(!squarefree[n]||!squarefree[n+2])continue;
  const y=parity[n]^parity[n+2];
  for(let i=A.length-1;i>=0;i--){
    const [a,x]=A[i];if(2*a<n)break;
    const k=x^y, bank=P.get(k)??[];
    for(const [c,d] of bank){
      const v=[a,n,c,d].sort((u,w)=>u-w);
      if(new Set(v).size<4||2*v[0]<n)continue;
      const q=gcd(gcd(gcd(v[1]-v[0],v[2]-v[0]),n-v[0]),v[0]*(v[0]+2));
      if(!first)first=[v,q];if(q>2&&!root)root=[v,q];
    }
    bank.push([a,n]);P.set(k,bank);
  }
  A.push([n,y]);
}
if(JSON.stringify(first)!=="[[253,319,321,435],1]"||
   JSON.stringify(root)!=="[[2065,2191,3655,4069],3]")
  throw Error("primitive quartet minimum");
```
