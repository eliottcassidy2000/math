# Exact first-gate seed census on the 256-slot elementary clock

The [all-rank rank-two chart](https://github.com/eliottcassidy2000/math/blob/82c19b87463a2426cc04353617bb8f73c62b4c53/research/ramanujan_rule90_elementary_pfaffian_normal_form_rank_two_all_ranks.md) leaves only the zero-quadratic stratum for a full mod-4 census. On the elementary binary clock (C₂)^8 this stratum can be counted exactly by a five-orbit Walsh transform. The result is **3594421897192966885267408677870189676221263956874878779392** zero-augmentation seeds including zero. This is seed count, not the larger number of second-digit lifts.

Write positive-degree exterior coefficients A_j∈Λ^j F₂^8 and let Γ be the divided square from the earlier note. With A_1=A_2=0 the conditions are
`Γ(A₃)=0, A₃ A₄=0, Γ(A₄)+A₃ A₅=0`
in respective degrees six, seven and eight. Degrees six and higher of the seed itself are free.

## Five quadratic Walsh sums

A functional on degree six is, by volume duality, an alternating two-form ω of rank 2s. The scalar quadratic to sum over 56 cubic coordinates is the top coefficient of Γ(A₃)ω. Use ω with s disjoint active pairs of exterior generators. Its quadratic graph has triple vertices, joining two disjoint triples exactly when their complement is one of those active pairs.

For s=1,2,3 there is a generator v in no active pair. Every edge toggles whether its triple contains v, so the graph is bipartite. The bipartite matrix is wedge by ω from Λ² of the seven remaining generators to Λ⁴ of them, with complementary Λ³ pairing. Let u=7−2s be the number of inactive generators there. The rank separates by singleton occupancies of active pairs and by occupied inactive sites:
- Two inactive generators contribute binomial(u,2).
- One inactive and one active singleton contribute 2su if s≥2.
- Two active singletons from different pairs contribute 4 binomial(s,2) if s≥3.
- One full active pair contributes s−1 (the single-to-pair incidence matrix on s sites).
The first three ranks count one nonzero output per fixed occupancy, provided an unused active pair is available; the last rank has exactly the constant-vector kernel. Thus the three bipartite ranks are 10,16,20.

For s=4, a triple must contain either one or three singly occupied active pairs. With three occupied singleton pairs, the remaining pair gives a disjoint edge by toggling all three choices, for 16 independent edges across the four possible omitted pairs. With one singleton pair fixed, each side has three choices of which other pair is full. They all connect except to the same full-pair choice on the opposite side. Its bipartite rank is two; the four singleton pairs add eight. Thus the full rank in bipartite form is 24. At s=0 it is zero.

Every such bipartite quadratic has Walsh sum 2^(56−b_s), where b_s=(0,10,16,20,24): sum first over one side and count the kernel of the matrix. With R_s the number of alternating rank-2s forms, the number of valid cubic parts is
`C=2^(-28) Σ_(s=0)^4 R_s·2^(56−b_s)=66,312,011,776.`
Here R_s equals the Gaussian binomial for a 2s-dimensional image times the number of nondegenerate alternating forms there, |GL(2s,2)|/|Sp(2s,2)|. The same Walsh argument works with q in place of 2.

## Finish using the number of linear exterior factors

For a nonzero cubic A let k=dim{v:vA=0}. This means divisibility by every generator in some k-dimensional basis, so k is 0, 1, or 3. The three-dimensional kernel is exactly a nonzero decomposable cubic, giving N₃=97,155. All cubics divisible by a linear factor automatically have Γ=0. Count line–cubic incidences: each of the 255 lines divides 2^21−1 nonzero cubics; a decomposable cubic is counted seven times. Hence N₁=534,093,420 and N₀=C−1−N₁−N₃=65,777,821,200.

The rank of the degree-seven map A₄↦A₃A₄ is 8−k by complementary duality with v↦vA₃. For each nonzero A₃ the degree-eight map on A₅ is a nonzero scalar pairing, so it can match Γ(A₄) exactly. With 37 free coordinates in degrees six to eight, that gives 2^(154+k) choices. If A₃=0, the only test is Γ(A₄)=0 at the top, a split quadratic on 35 complementary pairs of quartic coordinates, with 2^69+2^34 zeros. The 56-dimensional A₅ is then entirely free. The rank-zero quadratic part therefore contributes
`(2^69+2^34)2^93+N₀2^154+N₁2^155+N₃2^157.`
Add the earlier rank-two chart contribution 10795·2^177 to obtain the result. Each seed has 2^255 lifts with zero augmentation modulo four. The marked Walsh calculation uses equality of actual within-graph coefficients, not a claim about later finite precision, prime folds, or global descent.

Replay verifies all five Walsh ranks by independent symplectic elimination and computes the exact census.

```js

const W=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const triples=[];for(let x=0;x<256;x++)if(W(x)===3)triples.push(x);
const pc=x=>{let w=0;for(;x;x&=x-1n)w++;return w;};
function gauss(s){
 const pairs=Array.from({length:s},(_,i)=>3<<(2*i)),E=[];
 for(let i=0;i<triples.length;i++)for(let j=0;j<i;j++)if(!(triples[i]&triples[j])&&pairs.includes(255^(triples[i]|triples[j])))E.push([i,j]);
 const F=E.map(([i,j])=>[1n<<BigInt(i),1n<<BigInt(j)]);
 function Q(x){let z=0;for(let [i,j] of F)if((x&i)&&(x&j))z^=1;return z;}
 function B(x,y){return Q(x^y)^Q(x)^Q(y);}
 let A=triples.map((_,i)=>1n<<BigInt(i)),t=0,a=0;
 for(;;){
  let p=-1,q=-1;
  outer:for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(B(A[i],A[j])){p=i;q=j;break outer;}
  if(p<0)break;
  let x=A[p],y=A[q];a^=Q(x)*Q(y);t++;
  A=A.filter((_,i)=>i!==p&&i!==q).map(z=>z^(B(z,y)?x:0n)^(B(z,x)?y:0n));
 }
 return {s,rank:2*t,rad:A.length,arf:a,zero:A.some(Q),sum:A.some(Q)?0n:(a?-1n:1n)*2n**BigInt(56-t)};
}
const gb=(n,k)=>{let a=1n,b=1n;for(let j=0;j<k;j++){a*=2n**BigInt(n-j)-1n;b*=2n**BigInt(k-j)-1n;}return a/b;};
const G=Array.from({length:5},(_,s)=>gauss(s)); 
function rankCount(s){
 let a=1n,b=1n;for(let i=0;i<2*s;i++)a*=2n**BigInt(2*s)-2n**BigInt(i);
 b=2n**BigInt(s*s);for(let i=1;i<=s;i++)b*=2n**BigInt(2*i)-1n;
 return gb(8,2*s)*(a/b);
}
let total=G.reduce((x,g)=>x+rankCount(g.s)*g.sum,0n);
if(total%2n**28n||G.reduce((a,g)=>a+rankCount(g.s),0n)!==2n**28n)throw Error("total");
let cubics=total/2n**28n,N3=gb(8,3),N1=255n*(2n**21n-1n)-7n*N3,N0=cubics-1n-N1-N3;
let rankZero=(2n**69n+2n**34n)*2n**93n+N0*2n**154n+N1*2n**155n+N3*2n**157n;
let seeds=rankZero+gb(8,2)*2n**177n;
console.log(G.map(({sum,...v})=>({...v,mult:String(rankCount(v.s)),sum:String(sum)})));
console.log({cubics:String(cubics),N0:String(N0),N1:String(N1),N3:String(N3),seeds:String(seeds)});

```
