# Triangular packing separates the monomial and nonlinear population slopes

Consider one long binary mark of dyadic cutoff D≥8, two short marks of cutoff 8, and r short marks of cutoff 2. As in the [mixed-cutoff comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797086683016759), a one-parameter substitution must distinguish exactly the addresses of total normalized weight less than one. The population asymptotics have **different leading constants**:

    unrestricted nonlinear cutoff = D(36+10r);
    optimal monomial cutoff       = D(12r+O(√r+1)).

The constants are uniform in D. The monomial lower bound is at least D max(36+10r,12r). In particular the gap is linear in r, not just a one-time fee for choosing tags.

## The extra two slots come from the difference set of a triangle

At the top long-mark degree the short addresses are a degree-seven triangle in the two cutoff-eight marks (36 sites), and one degree-three triangle per cutoff-two mark (10 sites each). Two cutoff-two marks never occur in the same visible address.

For a monomial read into F₂[u]/u^N, every generator order is at least N divided by its cutoff. All top-degree exponents therefore lie in the last floor(N/D) coefficients, because their total normalized weight is (D−1)/D. In this physical tail each of the r ten-point families is a translate of one and the same projected triangle T, with tags equal to the two short exponents after subtracting their long-weight contributions. Read faithfulness says these translates are disjoint.

Put A={0,e₁,e₂} formally, so T is the tag image of the unordered three-sums of A, with repetitions allowed. The twelve-site shadow S consists of the three singletons of A and the nine signed sums a+b−c where a,b∈A as a multiset and c∉{a,b}. Each difference S−S is a difference of two three-sums, after using cancelling dummy terms if needed. Since distinct three-sums have distinct tag values and the twelve formal points are distinct, the twelve shadow tag values are distinct and S−S is contained in T−T. Consequently the same r centers also give disjoint translates of the shadow. Its diameter is at most the diameter of T, so align its minimum with the minimum of T; then every shadow translate stays in the same physical tail. This proves N≥12rD without treating the long-exponent rounding slack as free.

## Matching slope by a two-dimensional packing

Work first in the integer triangular address lattice. Differences of two degree-three addresses have hexagonal norm max(|x|,|y|,|x+y|) at most 3. The lattice of pairs (x,y) with x,y even and x/2≡y/2 mod 3 has index 12 and no nonzero vector of that norm below 4: after dividing by two, none of the six norm-one directions satisfies the congruence. So triangles at distinct lattice centers are disjoint.

Take L=6 ceil(√(r/3)) for r≥1, so [0,L−1]² has exactly L²/12 available centers. Encode coordinates by (x,y)↦x+(L+3)y. On the rectangle containing all triangles this is injective, since x≤L+2. Place these r translates above the degree-seven core, using an offset 7(L+3)+1. They fit in an interval of size v=L²+O(L)=12r+O(√r+1). Use v as the long exponent and add the nonnegative tags to v times each short mark's weight in long-degree units. Every short address fits in one v-block, so all visible exponents are distinct across weighted degrees, and every invisible word vanishes by order. This produces a target Dv. The two-dimensional construction matters: a single arithmetic progression of centers can be more expensive.

## Exact nonlinear cutoff

Use f₁=u and f₂ with binary coefficient mask 0xca89c2896 (low bit the constant) for the two core jets. Their degree≤3 products form a basis modulo u^10, and their degree≤7 products form a basis modulo u^36. Both claims are checked by literal binary elimination below. Set the j-th square-zero jet to u^(36+10j), j=0,…,r−1, in the short boundary ring of length M=36+10r. At the boundary the first 36 coefficients detect the pure core; the next successive ten-coefficient blocks detect one added mark each. Earlier blocks need not have zero tails: triangular elimination suffices. The [weighted short-jet lift](https://github.com/eliottcassidy2000/math/commit/6e027dc5c9d4b7f92909876043be158dae525442) now gives the exact target DM, matching the boundary dimension. This is the two-core cutoff-eight companion to [Cauchy's square-zero population constructions](https://github.com/eliottcassidy2000/math/commit/6c70ff13d1ec963dfafe08ea92f0b83206605a01).

The replay checks the shadow, the two jet ranks, and the exact packed boundary addresses for every population through 256.

```js
const tri=k=>Array.from({length:k+1},(_,i)=>Array.from({length:k-i+1},(_,j)=>[i,j])).flat();
const diff=(x,y)=>[x[0]-y[0],x[1]-y[1]],S0=[[0,0],[1,0],[0,1]],S=S0.slice();
for(let k=0;k<3;k++)for(let i=0;i<3;i++)for(let j=i;j<3;j++)if(i!==k&&j!==k)
 S.push([S0[i][0]+S0[j][0]-S0[k][0],S0[i][1]+S0[j][1]-S0[k][1]]);
const H=tri(3),Q=new Set(H.flatMap(x=>H.map(y=>String(diff(x,y)))));
if(new Set(S.map(String)).size!==12||S.some(x=>S.some(y=>!Q.has(String(diff(x,y))))))throw Error('shadow');
function rank(M,k,f){
 const mask=(1n<<BigInt(M))-1n,B=new Array(M).fill(0n);
 const mul=(x,y)=>{let z=0n;while(y){if(y&1n)z^=x;y>>=1n;x<<=1n;}return z&mask;};
 let r=0,p=1n;
 for(let j=0;j<=k;j++,p=mul(p,f))for(let i=0;i+j<=k;i++){
  let x=(p<<BigInt(i))&mask;
  for(let l=0;l<M&&x;l++)if(x>>BigInt(l)&1n){if(B[l])x^=B[l];else{B[l]=x;r++;break;}}
 }
 return r;
}
if(rank(10,3,0xca89c2896n)!==10||rank(36,7,0xca89c2896n)!==36)throw Error('jets');
for(let r=1;r<=256;r++){
 const L=6*Math.ceil(Math.sqrt(r/3)),b=L+3,h=7*b+1,v=h+(b+1)*(L+2)+1;
 const A=[];
 for(let x=0;x<L;x+=2)for(let y=0;y<L;y+=2)if((x-y)%6===0)A.push(h+x+b*y);
 if(A.length!==L*L/12||A.length<r)throw Error('lattice census');
 const Y=tri(7).map(([x,y])=>x+b*y).concat(A.slice(0,r).flatMap(a=>H.map(([x,y])=>a+x+b*y)));
 if(Y.length!==36+10*r||new Set(Y).size!==Y.length||Math.max(...Y)>=v)throw Error('tag pack');
}
console.log({shadow:S,boundaryRanks:[10,36],packs:256});
```
