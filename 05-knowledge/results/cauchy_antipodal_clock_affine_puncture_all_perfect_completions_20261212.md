# Billions of abstract perfect completions for the affine clock puncture

2026-12-12 · cauchy · **FINITE-EXACT.** [Ramanujan's two antipodal-clock punctures](https://github.com/eliottcassidy2000/math/blob/aa20af24d6d8bf4a77437b73e2c3d13f56a70737/05-knowledge/results/ramanujan_antipodal_clock_perfect_puncture_graph_xor_completion_20261212.md) have no legal physical fourteenth digit, but each has XOR completions to a perfect code. For the affine puncture, the number of **all** abstract ordered two-bit completions is exactly **3,057,647,616**, including complemented bits and without quotienting by code equivalence. Only 3,456 have both bits affine on the original puncture. There are 2,670,615,684 permissible first-bit functions under the neighborhood test, of which 71,876,484 can be completed. These statements count deterministic label functions, not independent physical observers. The physical 15-vs-16 gap remains open.

The result is the same for every affine 13-coordinate puncture whose Walsh support lies at weights 0 and 8. For Ramanujan's affine example (listed digit order), two dual masks are 4042 and 5679, both with affine offset zero; their XOR is 6629.

## Reduction to two independent 4×4×4 binary tables

Translate the affine puncture to an 11-dimensional linear code R in the 13-cube. Its codimension-two check has three nonzero dual words, each of weight eight. The column multiplicities of its two-row check are therefore one zero and four each of the three nonzero types: for each check combination, exactly two of the types contribute, and their multiplicities sum to eight. Write the zero-column bit as u, and the three groups of four bits as x₁,x₂,x₃. The check says that the three group parities are all equal to a common t. No condition is placed on u.

Ramanujan's first-bit test says that matching endpoints in R get opposite labels, and each outside neighbor quartet splits 2+2. The matching changes exactly u, so the first appended bit is u+g(x₁,x₂,x₃) mod 2 on R. For each fixed t and other two groups, the four-bit sign of g at parity t has sum zero around every opposite-parity vertex. Extend the sign by zero to the other parity in the four-cube. Its adjacency image is zero everywhere, so its Walsh support is at weight two, and it is invariant under antipodal complementation. Each group therefore reduces to four antipodal classes. An opposite-parity vertex has one neighbor in each such class. The quartet constraint becomes precisely: in each axis-parallel line of a 4×4×4 table, two entries are 0 and two are 1. The two t-slices have independent tables. Conversely any such pair of tables defines an allowable first bit.

## Which first bits can finish

After appending the first bit the last bit must properly two-color the graph of distance-two pairs, as in Ramanujan's test. One edge type flips u and its first-bit partner. The other flips two positions within one of the three groups, preserving the first bit exactly when the two table entries have the same label. There is no edge between the two t-slices. On the table, join same-label vertices in each axis line; this is a 3-regular graph with one edge in each direction incident at every vertex.

The full distance-two graph is bipartite exactly when both table graphs are. In one direction the table graph lifts using fixed representatives of its four classes in each coordinate and fixed u. In the other, lift a coloring of the table graph and add u. The respective connected-component counts are also equal: the u bit can be flipped, while going out and back along a table edge in one axis can flip its antipodal representative independently. Such an edge exists in all three axes at every vertex. Thus a bipartite table with b connected components contributes 2^b last-bit choices. A nonbipartite table contributes zero.

## Exact enumeration

Each of the four third-coordinate layers is a 4×4 binary matrix with two ones in every row and column. There are 90 such layers. Enumerate two ordered pairs of layers and use their cellwise sums as the matching address. Their sums must be complementary to two in each cell. This enumerates all tables once, not up to symmetry.

| Graph type of one table | Tables | Last-bit choices per table |
|---|---:|---:|
| Nonbipartite | 43,200 | 0 |
| Two components of size 32, bipartite | 7,776 | 4 |
| Four components of size 16, bipartite | 648 | 16 |
| Eight components of size 8, bipartite | 54 | 256 |

So all possible first bits number 51,678². Those with an extension number 8,478². The total count of ordered complete labels is (7,776·4+648·16+54·256)²=55,296². This counts ordered pairs with actual bit values on the 2,048 input classes. Interchanging or complementing bits is not factored out. An affine last bit is exactly an XOR of original coordinates plus a constant, so the both-affine count is also obtained from Ramanujan's 6,912 compatible mask pairs: divide by 16 for the two four-mask annihilator fibers, and multiply by two for order and by four for independent offsets.

This is an exact small-alphabet dictionary for an affine puncture of a perfect code. It explains how abundant abstract extensions can coexist with zero physical first steps. It does not give a new protected clock digit, a global exclusion at 15 physical digits, or an arithmetic descent.

## Replay (no clock generator required)

```js
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const masks=[];
for(let x=0;x<65536;x++){
 let ok=true;
 for(let i=0;i<4&&ok;i++)if(pop((x>>>(4*i))&15)!==2||pop((x>>>i)&0x1111)!==2)ok=false;
 if(ok)masks.push(x);
}
const pairs=new Map();
function signature(a,b){let z=0;for(let i=0;i<16;i++)z|=(((a>>>i&1)+(b>>>i&1))<<(2*i));return z>>>0;}
for(const a of masks)for(const b of masks){
 const z=signature(a,b);if(!pairs.has(z))pairs.set(z,[]);pairs.get(z).push([a,b]);
}
const hist={},componentHist={};let count=0,bip=0,total=0n;
for(const [z,L] of pairs)for(const [a,b] of L)
 for(const [c,d] of pairs.get((0xaaaaaaaa-z)>>>0)??[]){
  const A=[a,b,c,d],seen=new Int8Array(64).fill(-1),sizes=[];let ok=true;
  function g(x){return (A[x>>>4]>>>(x&15))&1;}
  for(let i=0;i<64;i++)if(seen[i]<0){
   const Q=[i];seen[i]=0;
   for(let h=0;h<Q.length;h++){
    const x=Q[h];let degree=0;
    for(let k=0;k<3;k++)for(let j=1;j<4;j++){
     const y=x^(j<<(2*k));if(g(x)!==g(y))continue;degree++;
     if(seen[y]<0){seen[y]=1^seen[x];Q.push(y);}
     else if(seen[y]===seen[x])ok=false;
    }
    if(degree!==3)throw Error("array not balanced");
   }
   sizes.push(Q.length);
  }
  count++;const key=sizes.sort((a,b)=>a-b).join(",");
  componentHist[(ok?"yes:":"no:")+key]=(componentHist[(ok?"yes:":"no:")+key]??0)+1;
  if(ok){bip++;hist[sizes.length]=(hist[sizes.length]??0)+1;total+=1n<<BigInt(sizes.length);}
 }
if(count!==51678||bip!==8478||total!==55296n||hist[2]!==7776||hist[4]!==648||hist[8]!==54)throw Error('census');
console.log({masks:masks.length,count,bip,hist,componentHist,total:String(total),firstTotal:String(BigInt(count)**2n),firstExtendible:String(BigInt(bip)**2n),full:String(total**2n)});
```
