# Sharp near-quarter certificates on the finite hard progression

For every prime p≡1 mod 840 up to **one billion**, there is an Erdős–Straus decomposition whose smallest denominator is at most **(p+83)/4**. The bound 83 is exact on this range: p=287567281 and p=651412441 both need residual 83 for their *smallest* possible first denominator. This statement is certified by exact integer enumeration of 264,770 primes; it is not a proof for the infinite progression or for [Erdős #242](https://www.erdosproblems.com/242).

The ceiling through 100 million is the smaller value 59 (attained at 10051441 and 32794441). Only three billion-range inputs need a residual above 59. Their decompositions are:
```
p=171348241, a=63: 42837076, 186916256784296, 309305507579848
p=287567281, a=83: 71891841, 373724163791286, 746834659004918
p=651412441, a=83: 162853131, 1278127230711926, 29735288762542358305758
```
These are literal checks of 4xyz=p(xy+xz+yz), not uniqueness claims for y,z.

## An exact finite choice of denominator banks

On the 6,556 hard-class primes through 20 million the sharp ceilings differ according to the allowed residual type:
```
allowed residuals          optimal largest a      fewest forms at that ceiling      number of optima
all a=3 mod 4                    59                          11                              5
prime a=3 mod 4                 107                          10                              3
safe prime a or a=3             467                          11                              2
```
The top residuals are necessary in their respective classes, witnessed by p=10051441, 3830401 and 18779041. For example one optimum with ceiling 59 is {3,7,11,15,23,31,35,39,47,55,59}. The two optimal safe banks have the same ten mandatory ports and exchange just 7 and 263. This complements the [safe-bank finite closure](https://github.com/eliottcassidy2000/math/commit/98b4d46627c9e7e69e16a255655c929db9c0c442) and [the factoring-free residue coverage of five near-quarter forms](https://github.com/eliottcassidy2000/math/commit/8ab38a1b81e2cb41573d06074172fef9656e3209); an exact finite factor-based census does not replace those modular density arguments.

## Why the minimum first denominator is exact, including composite residuals

For any decomposition ordered x≤y≤z, x>p/4. Every proposed x from there has residual a=4x−p≡3 mod 4. Below the reported ceiling a<p and (a,p)=1, so x and p are both units modulo a. The remaining equation factors:
```
(a y−px)(a z−px)=(px)^2.
```
A positive factor of (px)² has the form p^e d, e∈{0,1,2}, d|x². The divisibility test for y is p^e d≡−px mod a; it also forces the other factor to have the same residue, since these are units. The residues d/x of d|x² are exactly the divisor quotient set R/R, where R is the vector of residues of divisors of x. Thus the test is precisely whether R/R contains −1, −p, or −p^−1. Since R/R is inverse-stable, the last target need not be tested separately. The proof needs no field structure, and applies to composite a. Conversely each successful test gives positive integral y,z>x since a/(px)<1/x. Scanning a in increasing order proves the reported minimum. For the finite bank list, build the exact row-incidence masks at each of the three ceilings, and enumerate every subset of the available bank.

## Billion-range replay

The progression sieve marks 840j+1 at each possible prime divisor up to sqrt(10^9), taking care not to mark the sieving prime itself. Row factorization by those primes covers every trial denominator.

```js
const X=1000000000,PM=[];
for(let p=2;p*p<=X;p++)if(PM.every(q=>q*q>p||p%q))PM.push(p);
function hard(X){const m=Math.floor((X-1)/840),s=new Uint8Array(m+1);s[0]=1;
 for(const p of PM){if(840%p===0)continue;let a=0;while((840*a+1)%p)a++;
  for(let j=a;j<=m;j+=p)if(840*j+1!==p)s[j]=1;
 }return Array.from(s,(v,k)=>v?0:840*k+1).filter(Boolean);}
function good(p,a){let z=(p+a)/4,Ds=[1];for(const q of PM){if(q*q>z)break;while(z%q===0){z/=q;Ds=[...new Set([...Ds,...Ds.map(u=>u*q%a)])];}}
 if(z>1)Ds=[...new Set([...Ds,...Ds.map(u=>u*z%a)])];
 const S=new Set(Ds);for(const x of Ds)if(S.has(a-x)||S.has((a-p%a)*x%a))return true;return false;}
const rows=hard(X), hist={};let ceil=0,w=[],oldFails=0,q59=[];
for(const p of rows){let a=3;while(a<=467&&!good(p,a))a+=4;if(a>467)throw Error(p);hist[a]=(hist[a]??0)+1;if(a>59){oldFails++;q59.push([p,a]);}if(a>ceil){ceil=a;w=[];}if(a===ceil)w.push(p);}
if(rows.length!==264770||ceil!==83||w.join()!=="287567281,651412441"||q59.join()!=="171348241,63,287567281,83,651412441,83")throw Error("billion frontier");
for(const [P,x,y,z] of [
[171348241n,42837076n,186916256784296n,309305507579848n],
[287567281n,71891841n,373724163791286n,746834659004918n],
[651412441n,162853131n,1278127230711926n,29735288762542358305758n]
])if(!(x<y&&y<z)||4n*x*y*z!==P*(x*y+x*z+y*z))throw Error("literal witness");
console.log({n:rows.length,ceil,w,oldFails,first:q59,hist});

```

## Minimal banks through 20 million

The independent smaller sieve uses a least-prime-factor array, following [Gauss's finite replay](https://github.com/eliottcassidy2000/math/blob/ae22b5f9732bdac061aa3caa1abf6f6c01ee40f5/04-computation/erdos242_signed_port11_safe_bank_20261214.js).

```js
"use strict";
const MAX=20000000,s=new Int32Array((MAX>>2)+1000),co=new Uint8Array((MAX>>1)+1);
for(let p=2;p*p<s.length;p++)if(!s[p])for(let a=p*p;a<s.length;a+=p)if(!s[a])s[a]=p;
for(let p=3;p*p<=MAX;p+=2)if(!co[p>>1])for(let a=p*p;a<=MAX;a+=2*p)co[a>>1]=1;
const prime=p=>p===2||(p>2&&p%2===1&&!co[p>>1]);
function residues(p,q){let N=(p+q)/4,R=new Set([1]);while(N>1){const u=s[N]||N;N/=u;R=new Set([...R,...Array.from(R,x=>x*u%q)]);}return R;}
function succeeds(p,q){const R=residues(p,q);return Array.from(R).some(t=>R.has(q-t)||R.has((q-p%q)*t%q));}
function classify(p,q){let N=(p+q)/4,v=[];while(N>1){const u=s[N]||N;N/=u;if(u%q!==1)v.push(u%q);}v.sort((a,b)=>a-b);
 const squares=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
 const exceptions=q===11?["2,3","3,6","2,3,6"]:["2,3,5","2,3,14","2,3,5,14"];
 return v.every(x=>squares.has(x))?"S":exceptions.includes(v.join())?"X":"Y";
}
let rows=[];for(let p=841;p<=MAX;p+=840)if(prime(p))rows.push(p);

function covers(ports){
 const M=ports.map(()=>0n),U=(1n<<BigInt(rows.length))-1n,dp=[0n];
 const minA=[];
 for(let i=0;i<rows.length;i++){
  let lowest=Infinity;
  for(let j=0;j<ports.length;j++)if(succeeds(rows[i],ports[j])){M[j]|=1n<<BigInt(i);lowest=Math.min(lowest,ports[j]);}
  minA.push(lowest);
 }
 let k=ports.length+1,sets=[];
 for(let j=1;j<2**ports.length;j++){
  const bit=j&-j;dp[j]=dp[j^bit]|M[31-Math.clz32(bit)];
  if(dp[j]!==U)continue;
  const a=ports.filter((p,i)=>j>>i&1);
  if(a.length<k){k=a.length;sets=[];}if(a.length===k)sets.push(a);
 }
 return [Math.max(...minA),k,sets];
}
const A=Array.from({length:15},(_,i)=>4*i+3),P=Array.from({length:27},(_,i)=>4*i+3).filter(prime),S=Array.from({length:117},(_,i)=>4*i+3).filter(q=>q===3||(prime(q)&&prime((q-1)/2)));
const O=[A,P,S].map(covers);console.log(O);
if(O.map(([m,k,S])=>[m,k,S.length].join()).join(";")!=="59,11,5;107,10,3;467,11,2")throw Error("finite frontier");

```
