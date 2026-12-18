# Exact mixed mark frontier in the ten-cube

The [eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) needs a detailed small-shore census. Surprisingly the ten-cube has a completely linear frontier after one explicit gluing of two optimal parity shores. For at least m marked centers, the exact maximum center count is

    min(80, 144−m)    for 0≤m≤72;
    infeasible       for m>72.

Thus 80 centers support as many as 64 marks, then every center removed can buy one more mark until the 72-center contact-free endpoint. This is the mixed open/closed syndrome packing model, not a new ordinary binary coding bound.

## Why 80 and 144 are the two limits

Inside each parity shore distance is at least four. Puncturing a parity coordinate injects that shore into a distance-three code of length nine, of size at most 40. Hence the combined center count T≤80. The cross contacts (distance one) form a matching: two same-shore neighbors of a single point would be distance two. If that matching has c edges, at most T−2c centers are eligible for a mark. Deleting one endpoint of each contact leaves a binary length-ten code with distance at least three, of size T−c≤72. Thus T+m≤144 and m≤72. The classical A(9,3)=40 and A(10,3)=72 inputs are from [Östergård–Baicheva–Kolev and their code archive](https://users.aalto.fi/~pat/72.html); see also [Östergård–Pottonen–Phelps, §2](https://arxiv.org/abs/1104.4013) for the known optimal codes. The latter ordinary bound is used only for the upper bound; the mixed witness is checked independently below.

## One 80-center witness with exactly eight contacts

Use the [even (10,40,4) code from the authors' archive](https://users.aalto.fi/~pat/opt/40_4.txt) as shore A. For shore B take a coordinate permutation of A followed by XOR of 847, an odd vector. With bit positions numbered from 0 at the least significant bit, send old position i to p[i] using

    p = (8,0,3,6,1,5,7,2,4,9).

This pair has precisely the following contacts, listed as (A endpoint, B endpoint, changed bit):

    (99,107,3)  (184,168,4)  (293,309,4)  (510,502,3)  (537,529,3)  (706,722,4)  (863,847,4)  (900,908,3).

Both shores have 40 points. All eight matching edges are disjoint, so the 64 unmatched centers can already be marked. Delete one endpoint from each of j chosen contact edges, for any 0≤j≤8. This leaves T=80−j and permits 64+j marks. For any requirement m≤64 use the original 80-center witness. This proves the full upper envelope without assuming any classification of pairs of large shores.

The same deletion proof gives a dimension-free comparison: if F=A(n−1,3) and L=A(n,3), the upper envelope is min(2F,2L−m). It becomes exact whenever two parity shores of size F can be glued with exactly 2F−L contacts. In nine and eleven dimensions it is flat all the way to 40 and 144 marks respectively, since the ordinary distance-three codes attain twice their shortened sizes (using the same primary code results).

## Independent witness replay

```js
const A=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013];
const p=[8,0,3,6,1,5,7,2,4,9], u=847;
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
const perm=x=>p.reduce((z,j,i)=>z|((x>>i&1)<<j),0);
const B=A.map(x=>perm(x)^u), C=[];
for(const [i,S] of [A,B].entries()){
 if(S.length!==40||new Set(S).size!==40)throw Error("size");
 for(const x of S)if((pop(x)&1)!==i||S.some(y=>x!==y&&pop(x^y)<4))throw Error("shore");
}
for(const x of A)for(const y of B)if(pop(x^y)===1)C.push([x,y,Math.log2(x^y)]);
if(JSON.stringify(C)!=="[[99,107,3],[184,168,4],[293,309,4],[510,502,3],[537,529,3],[706,722,4],[863,847,4],[900,908,3]]")throw Error("contacts");
if(new Set(C.map(x=>x[0])).size!==8||new Set(C.map(x=>x[1])).size!==8)throw Error("not a matching");
```

Archive transfer: [one-shore extension](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) asks which centers can be charged once; [near-perfect isolation](https://github.com/eliottcassidy2000/math/blob/4c4a0b12a8dc85a46e695035be03c7ae0cf8ed52/research/split-witt-four-mark-frontier-and-near-perfect-isolation.md) explains why the earlier dimension was not simply this length-ten deletion line; the [named doubling lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dbc08a89b02e490ef7b2eed493cdb45c474de29d/sources/split-witt-doubling-lift-preserves-named-contact-matching.md) lifts each ten-cube point to 512 copies, providing `40960−512j centers with 32768+512j marks` at dimension 20. The last is a lower-bound family only, not an exact dimension-twenty frontier. None of the claims glues an absolute shtuka.
