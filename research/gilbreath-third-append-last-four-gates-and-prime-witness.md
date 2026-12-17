# Gilbreath's third append: four last gates and an all-prime obstruction

The [two-append guarantee](https://github.com/eliottcassidy2000/math/blob/428bf0e7711e1ee1fc5f9049f31c6a510e132815/research/gilbreath-positive-two-append-renewal-through-two-million.md) allows every positive first half-gap through its ceiling, then every positive second half-gap through the new ceiling. It cannot extend to arbitrary third choices, even when all appended endpoints are prime. But after two appends, a sufficiently deep failing gate is forced into a four-position terminal zone of the *old* edge, and the exact terminal bit patterns can be classified.

## Second-neighbor inequality

Let a_0,...,a_(L−1) be the old drivers, b_0,...,b_L the drivers after a passing first append, and c_0,...,c_(L+1) after a passing second. Thus
```
b_(i+1)=|b_i−a_i|,    c_(i+1)=|c_i−b_i|.
```
For 0<=i<=L−2,
```
c_i − sum_(j>i)c_j <= a_i+a_(i+1) − sum_(j>=i+4)c_j.
```
Indeed c_i<=c_(i+1)+b_i, while c_(i+2)+c_(i+3)>=b_(i+2), and b_i−b_(i+2)<=a_i+a_(i+1). Neither new first driver needs to be small.

Suppose the old suffix is binary at depths >=D, with D>=1, and denote the last old nonzero driver by m. For D<=i<=L−2, a positive-gap hole caused by gate i forces a_i=a_(i+1)=1 and every c_j with j>=i+4 to vanish. Then b_j=0 for i+4<=j<=L, and a_j=0 for i+4<=j<L. In particular i is among m−3,m−2,m−1, and the corresponding adjacent old pair is 11. At i=L−1, since b_L<=1 after the first append and a_(L−1)<=1, a hole requires b_(L−1)=2, b_L=1, and therefore a_(L−1)=1. Gate L cannot fail because c_L−c_(L+1)<=b_L<=1. The final c_(L+1) is binary because the second append passed. Thus the only possible late gates are m−3 through m.

## The terminal tests are also sufficient for some three-append failure

Assume the old edge allows two-step renewal. If a_i=a_(i+1)=1 for some i>=D with i<=L−2 and no old nonzero driver after i+3, let u=a_(i+2), v=a_(i+3), padding with zeros as needed. Take the first half-gap x=sum a, one below the ceiling. All first comparisons subtract, so b_i=2+u+v and b_(i+1)=1+u+v. Choose the second half-gap by all-positive inversion up to i, setting c_i=b_i+b_(i+1)−u. This second half-gap is positive and at most sum b since c_i<=b_i+b_(i+1). Its local values are
```
(c_i,c_(i+1),c_(i+2),c_(i+3))=(3+u+2v,1+v,u,v),
```
with every later value zero (truncate at the actual end). The driver c_i exceeds the entire later sum by 2. A positive third half-gap that reaches zero at this gate is obtained by summing the earlier c drivers; it is positive because i>=1 and c_0 is the positive second gap. This third half-gap lies below its ceiling and gives leading value 3.

If a_(L−1)=1 and L−1>=1, instead take x at the old ceiling. Then (b_(L−1),b_L)=(2,1). Set c_(L−1)=3 by all-positive inversion, within the second ceiling, giving the terminal triple (3,1,0). Again take the third half-gap equal to the sum of c before the offending gate.

Consequently, **when all earlier gates are ruled out**, some three-append failure exists exactly when the last old driver is 1, or an adjacent 11 starts at one of m−3,m−2,m−1 in the binary suffix. These are existential choices among integers, not a criterion that the actual next three primes fail.

## Application in the reported Sponaugle range

Use the same published numerical inputs and the [permanent 3,902-odd-driver anchor](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) as the two-append proof, starting from an actual prime at or beyond 1,742,539 within the reported finite cutoff. The old edge is capped at 738 and binary from depth 1199. The fixed anchor survives both hypothetical appends, so for i<1199 the right side of the second-neighbor inequality is at most 1476−3902. No early gate can fail; also m>=57,344 on the old edge itself. The four-position terminal classification is therefore exact in this finite range, conditional on those reported computational inputs. It does not require either new edge to be globally binary or its hypothetical gap to be at most 738.

## Earliest all-prime three-append obstruction by ending prime

Start from the exact prime prefix ending at **11** and append **19, 29, 31**. The half-gaps are (4,5,1), strictly below the three successive ceilings (5,8,8). The old driver edges and their updates are
```
(2,1,1) -> (4,2,1,0) -> (5,1,1,0,0) -> (1,4,3,2,2,2).
```
The full leading values are 1,1,3. This is the unique earliest witness by final prime: enumerate the 36 positive subceiling three-append choices with all appended endpoints prime at most 31. The 19 and 29 appends skip primes, so this is not a counterexample to Gilbreath. As in the [least-wheel ranking reversal](https://github.com/eliottcassidy2000/math/blob/99f78e9bd9938644a118cac22a71c4fab6cfb804/research/gilbreath-triangular-repeat-wheel-finite-ranking-reversal.md), replacing the actual chronological constraint by a weaker admissibility test changes the answer.

```js
function primeWitness(M=5000){
const C=new Uint8Array(M+1),P=[];for(let n=2;n<=M;n++)if(!C[n]){P.push(n);for(let j=n*n;j<=M;j+=n)C[j]=1;}
function f(a,x){const b=[x];for(const z of a){x=Math.abs(x-z);b.push(x);}return b;}
function cap(a){return 1+a.reduce((s,v)=>s+v,0);}
let a=[],best=null,num=0,witnesses=[];
for(let i=1;i<P.length-1;i++){
 const q=P[i];if(best&&q>=best.s)break;
 for(let r=i+1;r<P.length&&P[r]<=q+2*cap(a)&&(!best||P[r]<best.s);r++){
  const x=(P[r]-q)/2,b=f(a,x);
  if(b.at(-1)>1)throw Error("unexpected first");
  for(let t=r+1;t<P.length&&P[t]<=P[r]+2*cap(b)&&(!best||P[t]<best.s);t++){
   const y=(P[t]-P[r])/2,c=f(b,y);
   if(c.at(-1)>1)throw Error("unexpected second");
   for(let s=t+1;s<P.length&&P[s]<=P[t]+2*cap(c)&&(!best||P[s]<=best.s);s++){
    num++;const z=(P[s]-P[t])/2,d=f(c,z);
    if(d.at(-1)>1){const w={q,r:P[r],t:P[t],s:P[s],half:[x,y,z],cap:[cap(a),cap(b),cap(c)],a,b,c,d};if(!best||w.s<best.s){best=w;witnesses=[];}witnesses.push(w);}
   }
  }
 }
 a=f(a,(P[i+1]-q)/2);
}
return {best,witnesses,num};}
const r=primeWitness(31);
if(r.num!==36||r.witnesses.length!==1||r.best.q!==11||r.best.r!==19||
   r.best.t!==29||r.best.s!==31)throw Error(JSON.stringify(r));
console.log(r);
```
