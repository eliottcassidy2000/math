# A full fixed-span cap-six Gilbreath crown

[Erdős's cap-five theorem](https://github.com/eliottcassidy2000/math/blob/aa4d361697b60432b7b1153ae637c1269e26fcf3/research/erdos-gilbreath-wheel105-all-span-total-unimodularity.md) proves all-span total unimodularity and finds a cap-six local crown whose columns had unequal spans. Here the crown lifts to the actual fixed-span fiber of wheel 1155. In particular the half-gap cap 5 is sharp for the all-span total-unimodularity assertion.

Take root 271 mod 1155. Use the three four-gap prefixes `3263,3245,3623` of half-span 14 and the three six-gap suffixes `453436,615436,633436` of half-span 25. All nine tapes are legal on the wheel, have the same physical cut and read index, finish at half-span 39 with state `(6,3,2,2)`, and have ten half-gaps. Target the anisotropic fourth row `111111`. The actual labeled observations across the square are

```
111111  111111  113111
111111  131111  111111
131111  111111  111111
```

Consequently the accepted matrix, after reversing the column order, is
`[[0,1,1],[1,0,1],[1,1,0]]`. Its determinant is 2 and its Smith diagonal is `1,1,2`; the minor has rank 3 over Q and rank 2 over F2. This is a minor of the full pinned incidence matrix, not a claim about the full matrix's Smith form.

## Common arithmetic admissibility

The nine corners use only these 14 half-offsets, after taking their union:
`0,3,5,9,11,14,18,20,21,23,26,30,33,39`.
Twice those offsets fails to fill any class system at the primes 2,3,5,7,11,13. Larger primes have more classes than there are sites. Thus all nine corners have a **common all-prime admissible envelope**. By CRT the base phase 271 can be extended to every finite wheel. This is not a claim of consecutive prime tapes, much less simultaneous adjacency of different branches at the same root.

## Literal replay

```js
const P=["3263","3245","3623"],S=["453436","615436","633436"];
const want=[["111111","111111","113111"],["111111","131111","111111"],["131111","111111","111111"]];
const U=new Set([0]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let E=[],t=0,w="";
 for(const [k,g] of [...P[i]+S[j]].map(Number).entries()){
  t+=g;U.add(t);
  if(![3,5,7,11].every(p=>(271+2*t)%p)||g>6||k===3&&t!==14)throw Error("carrier");
  let F=[g],x=g;for(const y of E)F.push(x=Math.abs(x-y));
  if(F.length===5)w+=F.pop();E=F;
 }
 if(t!==39||E.join()!=="6,3,2,2"||w!==want[i][j])throw Error("fixed fiber");
}
for(const p of [2,3,5,7,11,13])
 if(new Set([...U].map(t=>2*t%p)).size===p)throw Error("inadmissible at "+p);
```

The search first looked for the crown in the four-emission local transfer; it then synchronized the three suffixes until they agreed in physical offset, target continuation, and full terminal state. Here the three local suffixes already have equal half-span 16 after four steps. A common continuation `36` erases the remaining state difference and emits `11` on all nine corners.

## Full matrix, with zero rows and columns removed

Enumerate all wheel-legal words of lengths four and six at the indicated half-spans. Keep entries that read `111111` and end at `(6,3,2,2)`. The nonzero rows are `3245,3263,3623,5423` and nonzero columns are `435436,453436,615436,633436`, in that order. The rows read `1101,1110,0011,1111`, giving exactly 12 tapes. This full matrix has two identical columns and a unit 3-minor (rows 1,2,4, columns 1,3,4), so its nonzero Smith factors are all 1. The determinant-two minor disproves total unimodularity, but does not itself give torsion in the cokernel of the entire matrix. The extra prefix and suffix also visit only points within the same 14-site envelope; a prime-phase filter preserving that envelope does not remove the extra row or column.

For reproducibility append the following to the literal replay:

```js
function legal(a,b,k){
 const out=[];
 function go(t,w){
  if(w.length===k){if(t===b)out.push(w);return;}
  if(b-t<k-w.length||b-t>6*(k-w.length))return;
  for(let g=1;g<=6;g++)if([3,5,7,11].every(p=>(271+2*(t+g))%p))go(t+g,w+g);
 }
 go(a,"");return out;
}
function hit(w){
 let E=[],v="";
 for(let g of [...w].map(Number)){
  let L=[g];for(const e of E)L.push(g=Math.abs(g-e));
  if(L.length===5)v+=L.pop();E=L;
 }
 return v==="111111"&&E.join()==="6,3,2,2";
}
const left=legal(0,14,4),right=legal(14,39,6);
const A=left.filter(a=>right.some(b=>hit(a+b))),B=right.filter(b=>left.some(a=>hit(a+b)));
if(A.join()!=="3245,3263,3623,5423"||B.join()!=="435436,453436,615436,633436"||
 A.map(a=>B.map(b=>Number(hit(a+b))).join("")).join()!=="1101,1110,0011,1111")
 throw Error("full fiber");
```

## A fixed incoming history makes the full cokernel torsion visible

Use [Hadamard's common history](https://github.com/eliottcassidy2000/math/blob/480f89fe688e473de2263c860a0aa35734af0d1c/research/hadamard-gilbreath-crown-tensor-sharp-carrier.md) `1357`, starting at 239 mod 1155 and ending at the old root 271. Observe `2112111111` after those four gaps. On the full cap-seven pinned fiber (including the fixed history), the initial part of the observation admits exactly the three nonzero rows `3245,3263,3623`; the previous extra row `5423` emits `0110` instead of `2112`. The four columns are unchanged. The full matrix now has rows `1101,1110,0011`: two columns agree, and deleting the duplicate leaves the crown with Smith diagonal `1,1,2`. Thus its entire nonzero Smith list has a factor 2. There are eight tapes, rather than just the six on the selected minor. This also holds allowing cap eight after the fixed history, without changing the support.

To replay, in the full-fiber code allow maximal gap 7 in `legal` in place of 6. In `hit`, replace `[...w]` by `[..."1357"+w]` and compare `v` to `2112111111`. The nonzero row list, column list, and matrix must be as above.

## The full-fiber torsion threshold is already cap six

A different wheel phase removes the need for any marked initial history. Start at 824 mod 1155, pin the four-gap cut at 856 (half-span 16), and take nine more gaps to the endpoint at 934 (suffix half-span 39). Use observation `111000011` and terminal register `4,1,0,1`, with gap cap 6 throughout. Exhaustive replay gives the complete nonzero incidence matrix:

```
     326436654 362436654 542436654 546632454 564632454
4336     1         0         1         1         1
4354     0         1         1         1         1
4516     1         1         0         0         0
4534     0         1         1         1         1
```

There are 14 tapes. After deleting the duplicated row and columns the matrix is the crown itself, so the complete nonzero Smith list is `1,1,2`. This is sharp by the cited cap-five theorem.

To replay use the four- and six-gap enumeration above with base root 824, cut half-span 16, final half-span 55, and right length nine. In `hit` compare the word to `111000011` and the terminal state to `4,1,0,1`; do not prepend a history.
