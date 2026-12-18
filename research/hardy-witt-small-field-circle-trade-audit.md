# The zero set still names the circles at the intersection threshold

The usual support recovery argument for k disjoint circles needs Q+1>2k: a foreign circle meets their union in at most 2k points. At equality this argument fails. In the Miquelian plane, exact enumeration gives:

| Q | circles per decomposition | all disjoint families | different supports | largest support fiber |
|---:|---:|---:|---:|---:|
| 5 | 3 | 1,950 | 1,950 | 1 |
| 7 | 4 | 86,975 | 86,975 | 1 |

These are projective counts and hence also prove injectivity on the affine families. In Q=5 this is not because there are no foreign circles: 1,300 supports contain 12 foreign circles in addition to their three constituents, and the other 650 supports contain 11. None of those foreign circles participates in a second exact partition. This is the distinction between admitting an extra factor in the point set and supporting a coherent replacement of the entire factor bank. It complements the [separated-field extremizer theorem](https://github.com/eliottcassidy2000/math/blob/77b64a2f3035910a10883ac6ce34f7c8173333ea/research/witt-square-rank-staircase-separated-field.md), which need not hold at these small orders.

## Fourth completions need more than the full pair types

Use the [third-completion test](https://github.com/eliottcassidy2000/math/blob/527148f7d61fb6a3b926ef792a43105f84f40781/research/witt-three-disjoint-circles-exact-pair-completion.md) to name a pair as square or nonsquare from the size of its common neighborhood. The Q=7 audit gives:

| square-labeled edges in the triple | possible fourth circles | triple count |
|---:|---:|---:|
|1|2|58,800|
|1|3|51,450|
|3|3|19,600|
|3|7|2,450|

For explicit triples in F_7[ω], ω²=3, write C(c,r) for N(z−c)=r. The concentric triple C(0,1), C(0,2), C(0,4) has seven completions. The triple C(0,3), C(0,6), C(ω,6) has three. Every pair in either triple is disjoint and of square type. This is even an equality of the full *unordered pair normal forms*: the only possible nontrivial square ratios in F_7 are 2 and 4, which are inverses and differ only by exchanging the two circles. Thus knowing all three pair normal forms does not give the size of the common neighborhood of a triple.

At Q=5 the third-completion bit does suffice for the fourth: the 1,300 triples with one square-labeled edge each have one completion, and the 650 triples with three each have none. The 325 four-circle families match the number binom(26,2) of distinct pencils; every pencil has four circles and a disjoint pair determines its unique pencil, so there are no nonpencil full four-circle families at Q=5.

## Exact replay

Use all affine norm circles with nonzero radius and all projective line circles. The final bit is infinity. Fix nonsquares 2 and 3 for primes 5 and 7, respectively. Count unions as bit masks; the pair-common-neighbor size gives the labels 5 or 24 for the square case.

~~~js
function run(p,d){
 const md=x=>(x%p+p)%p,N=(x,y)=>md(x*x-d*y*y),C=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){let f=Array(p).fill(0n);for(let x=0;x<p;x++)for(let y=0;y<p;y++)f[N(x-a,y-b)]|=1n<<BigInt(x+p*y);C.push(...f.slice(1));}
 for(let m=0;m<=p;m++)for(let u=0;u<p;u++){let s=1n<<BigInt(p*p);for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(m===p?x===u:md(y-m*x)===u)s|=1n<<BigInt(x+p*y);C.push(s);}
 const g=C.map(a=>C.reduce((s,b,j)=>a&b?s:s|(1n<<BigInt(j)),0n)), pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;}, H3=new Map(),H4=new Map(),J={},I={};
 const bump=(G,key)=>G.set(key,(G.get(key)||0)+1);
 const e=Array.from({length:C.length},(_,i)=>g.map(a=>pc(g[i]&a))), z=p===5?5:24;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)if(!(C[i]&C[j]))for(let k=0;k<j;k++)if(!((C[i]|C[j])&C[k])){
 const S=C[i]|C[j]|C[k], g3=g[i]&g[j]&g[k], nc=pc(g3),square=(e[i][j]===z)+(e[i][k]===z)+(e[j][k]===z);bump(H3,S);J[square+":"+nc]=(J[square+":"+nc]||0)+1;
 if(p===5){let foreign=C.filter(c=>(S&c)===c).length-3;I[foreign+":"+nc]=(I[foreign+":"+nc]||0)+1;}
 for(let l=0;l<k;l++)if((g3>>BigInt(l))&1n)bump(H4,S|C[l]);
 }
 const dist=G=>{let R={};for(let v of G.values())R[v]=(R[v]||0)+1;return R};
 return {p,num:C.length,tri:dist(H3),quad:dist(H4),profile:J,foreign:I};
}
const A=run(5,2), B=run(7,3);
if(A.tri[1]!==1950||Object.keys(A.tri).length!==1||B.quad[1]!==86975||Object.keys(B.quad).length!==1)throw Error("support");
console.log(A,B);
~~~

The [tournament metagraph fiber census](https://github.com/eliottcassidy2000/math/blob/89ecde6f4d85dbcb71f2d7d3a2db5a2caced949a/05-knowledge/results/merged_metagraph_deep_s20co.out) suggests the same two questions: which alternate faces are locally compatible, and which really represent the same object? Here the support still has a single representation, whereas the pair labels fail to determine its next extensions. No cross-prime comparison follows.
