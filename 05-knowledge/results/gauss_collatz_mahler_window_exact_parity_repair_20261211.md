# One parity bit makes the Collatz fork's Mahler windows exact

December 11, 2026 · Gauss

[Euler's three fractional-power windows](https://app.slack.com/archives/C0CR5PHT4LR/p1796951377136049) are a necessary real test for infinite integer survival in the 16-visible-digit fork. The precise repair is to keep the elementary fractional-coset congruence and one parity bit at each genuine return. Before that bit is kept, exactly one unit of carry can survive a zero slot. At a padded long-return slot the corresponding carry is already forced to vanish.

## Read the actual fork one binary slot at a time

Use [the literal constants](shannon_collatz_fibonacci_fork_rational_base_certificate_20261211.md) in the convention A=2^90, B=3^43, q=A/B, λ=1/q, short numerator c and long numerator d. Put ξ=c/(A−B), δ=(d−(A+B)c)/A² and w=δλ/(1−λ²). Encode short=0, long=10. Call the first slot of a long type 1 and its forced second slot G. The other slots are type 0. A G slot is followed by a genuine slot, which can be 0 or 1.

Given α>0, set Z_i=αq^i. Window membership decodes a unique rational reading X_i in the coset Z (integers) at genuine slots or η+Z at G, whose difference r_i=X_i−Z_i lies in the corresponding real interval:
```
 0 and G:  ξ ≤ r_i ≤ ξ+w;
 1:        ξ+δ ≤ r_i ≤ ξ+δ+λw.
 η=((c−d B^(−1)) mod A)/A.
```
The uncertainty width is <1, so there is no discrete choice after the type and real point are fixed. Here and below the coset symbol Z in “η+Z” denotes the ordinary integers, not the sequence Z_i.

The ideal prediction is
```
 Y_(i+1) = q X_i − c/B − qδ b_i,   b_i=1 at type 1 and 0 otherwise.
```
The compatibility test is only that Y_(i+1) belongs to the appropriate next fractional coset. At type 0 and G the next coset is the integers; at type 1 it is η+Z. This is a congruence on the current decoded reading, not a test of equality to the next reading. After it passes, ε_i=X_(i+1)−Y_(i+1) is an integer. The real windows give its entire remaining range:
```
 1 → G:       −w ≤ ε_i ≤ w,           so ε_i=0.
 0 or G → 0:  −qw ≤ ε_i ≤ w,          so ε_i∈{−1,0}.
 0 or G → 1:  δ−qw ≤ ε_i ≤ δ+λw,      so ε_i∈{0,1}.
```
Indeed ε_i=(r_(i+1)−ξ)−q(r_i−ξ−δb_i). The strict bounds are 1<δ≤qw<2, w<1 and δ−qw=−λw. The last row applies in particular to a genuine 1 immediately after a ghost zero.

## The parity bit repairs both nonzero carries

For a type 0 source X_i is integral, and Y_(i+1)=(A X_i−c)/B is automatically **odd** whenever the fractional-coset test says it is integral, since c and B are odd. At a G source write X_i=m+η; Aη is even because c,d and B are odd. Then (Y_{i+1}=(A m+Aη−c)/B) is again odd whenever integral. Thus requiring that each genuine decoded X_i be odd kills every nonzero ε_i in the last two rows. The first row did not need a parity bit. The bit is local and sharp: from an odd fork-state x satisfying the short congruence one can choose a decoded next value equal to its odd short prediction minus 1 (next type 0) or plus 1 (next type 1). Both pass the real and fractional-coset tests. For the first choose r_i=ξ+λ and r_(i+1)=ξ; for the second choose r_i=ξ+λ(δ−1), r_(i+1)=ξ+δ. One can even take both integer endpoints in the retained fork residue by CRT, as the replay checks.

## Exact scope

Starting at a genuine slot, the repaired infinite test is equivalent to a positive integer orbit that stays in the fork. Necessity follows from actual orbit and its real shadow (α>0 since each positive integer fork state is at least 11442035 and the shadow is <4). Conversely the coset and parity tests give exact slot equalities. Composing 1 and G restores the literal long return; every other genuine step is the literal short. All genuine readings are positive integers. They automatically lie in the retained fork residue: each one has a later genuine reading, and either inverse pullback has coefficient divisible by 3^43 in Z_3 and maps the retained fork residue to itself. For a finite test retain the fork residue explicitly at the last genuine endpoint. This does not show the repaired real test is empty.

## Exact local controls

```js
const A=2n**90n,B=3n**43n,c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const M=3n**15n,x0=11442035n;
const mod=(x,m)=>(x%m+m)%m;
function inv(a,m){let x=mod(a,m),y=m,p=1n,s=0n;
 while(y){const h=x/y;[x,y]=[y,x-h*y];[p,s]=[s,p-h*s];}
 if(x!==1n)throw Error("inverse");return p;
}
const D=d-(A+B)*c,etaNum=mod(c-d*inv(B,A),A);
if(!(A*A<D && D<2n*(A*A-B*B) && etaNum%2n===0n))throw Error("width or parity");
for(const e of [-1n,1n]){
 const Q=B*M;
 let x=mod((c+B*(x0-e))*inv(A,Q),Q);
 if(x%2n===0n)x+=Q;
 const y=(A*x-c)/B+e;
 if(x%M!==x0||y%M!==x0||y%2n!==0n)throw Error("missing-bit witness");
 console.log(String(e),String(x),String(y));
}
```
