# The sharp two-step interior mark and an unbounded obstruction to deep mark covers

A mark means a certified interval for **one** input, not a lower bound on the distance of every strict input from the extremes. This is a follow-up to the [corrected zero-tail seam note](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md) and the [localized-prime-patch alternative](https://github.com/eliottcassidy2000/math/blob/b59d27e72086fd028016b99688692dcdcb709420/research/heraclitus-gilbreath-localize-exceptional-prime-gap-cones.md).

## Exact safe depth

Let all inputs lie in [0,C]. In a three-cell cone (a,b,c) the depth-two value is ||a−b|−|b−c||. When either exterior cell is marked x, reverse triangle gives the upper bound |a−c|≤max(x,C−x). When the center is x, each of the two first differences is in [0,max(x,C−x)], giving the same upper bound. It is attained at each site: take one endpoint equal to the middle and the other endpoint an extreme farthest from x, using reflection if necessary. Thus a known mark in [d,C−d] anywhere in **each length-three window** really does drop the whole row to cap C−d in two updates. With cap 77, [16,63] gives 63, sharply. For a depth-three cone, a single such mark at either central position is sufficient because it lies in both depth-two windows. For a depth-four cone the midpoint is sufficient by applying the depth-three assertion twice. These positional conditions are not arbitrary interval covers at larger depths.

## The failed deep-cover rule fails at unbounded depths, with true Boolean shadows

Let R_a repeat each entry a times. The integer identity Δ² R₂=R₂ Δ holds: the first differences are 0,|x_1−x_0|,0,|x_2−x_1|,… and the next duplicate every difference. Thus Δ^a R_a=R_a Δ for every a a power of two, and the same holds on cyclic or one-sided tapes when all needed inputs exist. This is an equality of full integer rows, not just the binary Pascal/Rule-90 shadow.

Take the periodic word (17,9,1,77), and mark only its 17s (a weight-16 bit; they really lie in [16,63]). Repeat every entry a times. Every length-(3a+1) window contains a marked entry because the longest unmarked run is 3a. Nevertheless the depth-3a row has value 68 at the left edge of every lifted period: the base three-step calculation is (8,8,76) → (0,68) → 68. For the same tape all observed parities may be given correctly; they cannot rescue the universal implication because the actual tape itself fails it. This is an integer-tape obstruction, not an assertion that those gaps belong to consecutive primes. It combines the finite cap-77 error with the block refinement from the parity clock, but uses exact integer dilation instead of assuming the Boolean projection controls height.

## Separately: actual prime patch tradeoffs

For the first 1,048,576 half-gaps from prime 3 through 16,290,089, at target cap C only the cones touching at least one raw gap >C need calculation once that exception list has been certified. The other cones inherit C by range monotonicity. The columns are target cap, earliest full depth attaining it, exceptional raw gaps, distinct affected cones at that depth, and distinct raw reads in their union:

| cap | first depth | exceptions | cones | raw reads |
|---:|---:|---:|---:|---:|
|72|3|8|32|56|
|70|6|11|77|143|
|68|10|21|231|441|
|66|11|30|360|690|
|64|13|42|588|1134|
|63|15|46|736|1426|
|62|16|65|1105|2145|
|60|20|79|1659|3239|
|58|23|112|2686|5239|
|56|29|164|4912|9639|

These are the earliest depths on the actual finite panel, because at every preceding depth an affected cone exceeds its target cap. The table counts gap reads only; a verifier separately needs the completeness of the exceptions (for example, the prime witness method in the localized-patch note), and the counts are not claimed minimal among certificates.

## Replay

```js
const M=16290089,N=1048576,c=new Uint8Array(M+1),p=[];for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const A=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2);
function solve(C){
 const exc=[];for(let i=0;i<N;i++)if(A[i]>C)exc.push(i);
 let R=0,max=0,test=0,read=0,cover=0,valid=[];
 for(let r=1;r<=100;r++){
   const seen=new Set, poss=new Set;
   for(let i of exc){for(let j=Math.max(0,i-r);j<=Math.min(N-r-1,i);j++)seen.add(j);for(let j=Math.max(0,i-r);j<=Math.min(N-1,i+r);j++)poss.add(j);}
   max=0;const a=new Uint8Array(r+1);
   for(let i of seen){a.set(A.subarray(i,i+r+1));for(let d=r;d>0;d--)for(let j=0;j<d;j++)a[j]=Math.abs(a[j]-a[j+1]);max=Math.max(max,a[0]);}
   if(max<=C){R=r;test=seen.size;read=poss.size;break;}
   valid.push(max);
 }
 return {C,R,test,read,exc:exc.length,max,valid};}
return [72,70,68,66,64,63,62,61,60,59,58,57,56].map(solve);
```

For the small integer theorem and the example, the following replay checks 447,552 cap-77 marked triples and the eight witness depths 3 to 384:

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=[];for(let a=1;a<=128;a*=2){
 let top=Array.from({length:8*a},(_,j)=>[17,9,1,77][(j/a|0)%4]);
 if(Array.from({length:top.length-3*a},(_,i)=>top.slice(i,i+3*a+1).some(x=>x>=16&&x<=63)).some(x=>!x))throw Error("cover");
 let row=top;
 for(let i=0;i<3*a;i++)row=D(row);
 if(row[0]!==68)throw Error("apex");
 W.push([a,3*a,row[0]]);
}
let checks=0;
for(let a=0;a<=77;a++)for(let b=0;b<=77;b++)for(let c=0;c<=77;c++)
 if([a,b,c].some(x=>x>=16&&x<=63)){checks++;if(D(D([a,b,c]))[0]>63)throw Error("triple");}
return {W,checks};
```
Both snippets are JavaScript function bodies.