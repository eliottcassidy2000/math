# 1024: a unique power solution, a five-vertex tournament split, and an elliptic 89 clock

2026-12-12. Three exact readings of the same identity, with the symmetry claims separated from the shared counts. The archive's [unlabeling note](https://github.com/eliottcassidy2000/math/blob/4a46a2a6eb0b8db5da2882cd8762ec4cfa51a4a8/07-reflections/unlabeling.md) starts from the 1,024 labeled five-vertex tournaments, while the earlier [century/prime-quartet clock](https://github.com/eliottcassidy2000/math/blob/2375040c718188ae62ffe9d72d0d6dd92e2d8dd1/05-knowledge/results/euclid_golay_paley_pants_twists_and_century_prime_clock_20261212.md) studies a distinct Golay overlap operator, not the elliptic point below.

## 1. The original family is rigid

The only positive integer solution of
```
2^(3X+1) = (3X+1)^Y + 3·2^X
```
is X=Y=3. In fact, allowing the coefficient 3 to vary over positive odd K<2^(2X) still gives only (X,Y,K)=(3,3,3).

Let n=3X+1, v=v₂(n). After division by 2^X the right binary residue is odd, so X=vY. In particular v≥1, X is odd because n is even, and v and Y are odd. The assumed bound on K gives
```
2^(3X) < n^Y < 2^(3X+1).
```
Consequently n>2^(3v), and exact valuation implies n≥2^(3v)+2^v. So
```
n^Y / 2^(3X) ≥ (1+2^(−2v))^Y,   Y=(n−1)/(3v).
```
If v≥5, then Y·2^(−2v)>2^v/(3v)>1, and the first two binomial terms already exceed 2. For v=3, n≥520, so Y≥58; the constant, linear, and quadratic terms of (1+1/64)^58 already exceed 2. Both contradict the strict upper bound. At v=1, Y=X, n>8 and X odd imply X≥3. If X≥5 then n≥16, so n^Y≥2^(4X)>2^(3X+1). Thus X=Y=3, and substitution forces K=3.

**Changing the top shift.** Replace +1 by +h, positive h, keeping K=3. The same valuation and lower size bound hold. If Y≥h, then n<2^(3v)·2^(h/Y), and 2^u≤1+u for 0≤u≤1, so
```
2^v ≤ n−2^(3v) < 3hv.
```
If Y<h, then 2^(3v)<n=3vY+1 implies 2^(3v)<3hv and again 2^v<3hv. This gives a finite exact search for every fixed h: keep odd v with 2^v<3hv, then either Y<h or n lies in the displayed gap and in its exact valuation class. The replay checks h≤64 and finds only the original solution. The whole range h≥1 is not classified here.

## 2. Why 1024 = 1000 + 24 has a literal tournament split

A labeled five-vertex tournament has ten independent edge choices. The regular ones form one isomorphism class with automorphism group C5. To see uniqueness, take a vertex v, order its out-neighbors a→b and in-neighbors c→d, then the degree-two conditions force b→c,d, a→c and d→a. A vertex stabilizer is trivial, since it must preserve each of the two directed pairs; the cyclic tournament supplies the five rotations. Thus there are 5!/5=24 regular tournaments and exactly 1,000 nonregular tournaments.

There are also 10³ ordered triples of unordered edges, with repetitions allowed. This equality of counts is not an S5-equivariant dictionary. More precisely, on any subgroup of S5 a bijection of these two sets can be equivariant only for the trivial subgroup or a five-cycle subgroup, and it exists in both cases.

* An involution fixes its transposed pair as an unordered edge, so it fixes an edge triple, but it cannot fix any tournament because it reverses such a pair.
* A 3-cycle fixes only the edge between its two unmoved labels, hence fixes one triple. On tournaments it has four edge orbits (internal triangle, each of the two spokes to a fixed label, and the fixed pair), hence fixes 16 tournaments; none is regular since the regular stabilizer is C5.
* A 5-cycle fixes no unordered edge. Any tournament it fixes is vertex-transitive and therefore regular. Hence both 1,000-element sets are free C5-sets, each with 200 orbits.
* By Cauchy's theorem and the divisors of 120, a subgroup without elements of orders two and three has order 1 or 5.

So the cubic count can share exactly the five-step rotation, not the full label symmetry. This also says why cardinal arithmetic by itself is not a structural identification.

## 3. An actual five-step clock at the Golay prime 89

On the cubic slice Y=3, put z=(3X+1)/2^(X/3). The power equation becomes z³+3=2^(2X+1), or
```
y² = x³ + 24,   x=2z, y=2^(X+2).
```
The original identity is the integral point P=(10,32). It has infinite rational order: tangent doubling gives 2P=(505/256,23053/4096), nonintegral, incompatible with rational torsion by [Nagell–Lutz](https://link.springer.com/book/10.1007/978-1-4757-4252-7).

Reduction mod 89 gives a literal five-cycle under repeated addition:
```
O → (10,32) → (35,1) → (35,88) → (10,57) → O.
```
Thus this reduction supplies an explicit cyclic carrier for the five tournament labels above. It does **not** identify the 89 Golay syndromes with elliptic points or the Frobenius order 11 there with this order 5. Over the prime quartet the exact point orders are instead 6,31,108,7:
```
p       11   23   31   89   101  103  107  109
#E      12   24   43   90   102  124  108   91
ord(P)  12    8   43    5     6   31  108    7
```
In particular the appearance of 31 at p=103 is a genuine point order, not the all-even Collatz alias modulo 31, and the group over p=89 has 90 points, not 89. These are precise comparisons of clocks, not a claim about absolute shtukas or a solution to Erdős #592.

## Replay

Checks exact shifted candidates after modular screening, all 1,024 tournaments, and elliptic point counts and orders.

```js
function power(a,n,p){let r=1n;while(n){if(n&1n)r=r*a%p;a=a*a%p;n>>=1n}return r}
const hits=[];let candidates=0;
for(let h=1;h<=64;h++)for(let v=1;(1n<<BigInt(v))<BigInt(3*h*v);v+=2){
 const lo=1n<<BigInt(3*v),hi=lo+BigInt(3*h*v),V=1n<<BigInt(v), xs=new Set();
 for(let y=1;y<h;y+=2)xs.add(BigInt(y*v));
 for(let n=lo+V;n<hi;n+=2n*V)if((n-1n)%3n===0n)xs.add((n-1n)/3n);
 for(const X of xs){
   if(X%BigInt(v)||X%2n===0n)continue;
   const n=3n*X+1n;if(n%(2n*V)!==V||n<=lo)continue;
   const Y=X/BigInt(v);candidates++;
   const e=3n*X+BigInt(h);
   if([1000003n,1000033n,1000037n].some(p=>(power(2n,e,p)-power(n,Y,p)-3n*power(2n,X,p))%p!==0n))continue;
   if((1n<<e)===n**Y+3n*(1n<<X))hits.push([h,Number(X),Number(Y)]);
 }
}
if(candidates!==726||JSON.stringify(hits)!=="[[1,3,3]]")throw Error("shift census");
const edges=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)edges.push([a,b]);
let regular=0;
for(let m=0;m<1024;m++){
 const d=[0,0,0,0,0];edges.forEach(([a,b],i)=>d[(m>>i)&1?a:b]++);
 if(d.every(x=>x===2))regular++;
}
if(regular!==24)throw Error("regular count");
const orders=[];
for(const p of [11,23,31,89,101,103,107,109]){
 const mod=x=>((x%p)+p)%p;
 function inv(x){for(let i=1;i<p;i++)if(mod(x*i)===1)return i;throw Error("inverse");}
 function add(A,B){
   if(!A)return B;if(!B)return A;
   const [a,b]=A,[c,d]=B;if(a===c&&mod(b+d)===0)return null;
   const m=mod(a===c?3*a*a*inv(2*b):(d-b)*inv(c-a));
   const x=mod(m*m-a-c);return [x,mod(m*(a-x)-b)];
 }
 const P=[10%p,32%p];let Q=null,k=0,N=1;
 do{Q=add(Q,P);if(++k>2*p)throw Error("point order");}while(Q);
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(mod(y*y-x*x*x-24)===0)N++;
 orders.push([p,N,k]);
}
console.log({candidates,hits,regular,orders});
```
