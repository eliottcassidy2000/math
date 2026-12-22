# Collatz: adaptive dyadic renewal of the joint 110 bank

For the specific family n=8^12 m−5, m≡1 mod 8, Hadamard's [joint spill bank](https://github.com/eliottcassidy2000/math/commit/c0f9efd503a0ea6704a2b1ed323e304ffe4caa59) leaves 1,777,870,314 of 32,768·3^14 marked cells. Here we keep the previously certified cylinders permanently and refine ONLY the remaining binary cylinders. Four new binary digits yield a certified joint coverage of at least **99.2126355158%**, even without knowing which parent has which number of surviving children. This is more than a marginal percentage. It is not a proof of Collatz.

## Exact monotone renewal

Let x=9^12 m−5. For each binary residue r modulo 2^L, r≡4 mod8, take the least positive m with x≡r. Run the three actual rails from x,x−2,x−5 for L shortcut steps as in [the initial two-place bank](https://github.com/eliottcassidy2000/math/commit/58d150226f5a0b2f716491ee115e8f6824a07732). A direct cutoff needs both strict slope decrease and actual decrease at this representative; a rotated join needs equality of actual endpoints AND equal odd count. Under m→m+2^L t these statements persist, since the slope at step j is 9^12·3^o·2^(L−j). The two other roots are n−2,n−5. Retain any certified cylinder at all deeper depths, rather than looking for the same witness again.

At an unresolved L-tail endpoint v, put O=24+odd count, T=36+L. Reverse odd operations (2^a v−1)/3, a≥1, have affine comparison slope 2^e·3^(O−j) at j≤O reverse odds and total exponent e; the original root has slope 2^T. Actual v smaller than root and slope no greater certify the whole cylinder. The reverse search is exactly the prior one except for the additional safe height pruning
```
2^(O−j)(v+1) >= 3^(O−j)(n+1).
```
Indeed each legal reverse odd step satisfies v'+1≥(2/3)(v+1), so even the cheapest possible suffix at the full remaining odd budget cannot reach below n. Earlier stopping cannot help either. With e+O−j>T, even all remaining operations of exponent one have too large a slope, also ruling out a shorter acceptable suffix. Both tests compare exact integers. All legitimate inverse odd steps from a positive integer stay positive (the smallest case is v=2,a=1). All congruences persist for lifts because the marked coefficient has enough factors of3.

Start at L18, then split every unresolved r modulo 2^L into r and r+2^L. Exact counts (direct descent, rotated join, inverse certificate, still unresolved):
| L | tested | direct | join | reverse | left | reverse states |
|---:|---:|---:|---:|---:|---:|---:|
|18|32768|28997|2054|721|996|7613756|
|19|1992|0|4|188|1800|13206419|
|20|3600|211|6|114|3269|27400998|
|21|6538|0|17|583|5938|56458567|
|22|11876|400|23|468|10985|119149085|

The four-bit lift has 15,936 descendants of old unresolved cylinders; 4,951 are now certified. Previously certified classes are never reassessed.

## Sorted weighted overlap, not independence

Replay Hadamard's H=8 joint bank exactly, retaining each parent residue's residual weight w_r = number of its still-uncovered ternary m mod3^14 digits. I obtained the published 556,588,350 newly covered cells, 36,545,778 prefix states and 281,113 tail states; initial ternary census 2,439,135, all least-positive tests pass. The 996 residual weights sum to 1,777,870,314; min 1,290,345 and max 2,343,834. Each of a parent's sixteen children has exactly the same old ternary weight, because the refinement modulus is a power of2 and 3^14 is odd. The new binary certificate removes that child's ENTIRE old residual ternary weight. This is true even when its ternary certificate was obtained by conditioning on the old binary residue: m=m0+2^18 t and the further condition is on t modulo 3^8. Fixing t modulo 16 leaves its mod3^14 possibilities unchanged.

For a robust lower bound without a parent-by-parent descendant ledger, sort w nondecreasing; the smallest possible removed weight from 4,951 children is obtained by taking all sixteen copies of each of the 309 smallest weights and seven copies of the 310th. This is just exchange of a selected larger weight with an unselected smaller one. Exact deduction = 8,701,553,939. Thus remaining cells ≤
```
16*1777870314 - 8701553939 = 19744371085
total = 32768*16*4782969 = 2507653251072
```
and coverage ≥99.212635515833%. This is a worst-case joint estimate, never an assumption of independent repair banks. A full parent/child ledger can only improve it.

## Replay of new binary refinement

```js
const K=12,A=9n**12n,B=8n**12n,p3=Array.from({length:100},(_,i)=>3n**BigInt(i)),p2=Array.from({length:120},(_,i)=>1n<<BigInt(i));
function inv(a,M){let t=1n,s=0n,b=M;while(b){let q=a/b;[a,b]=[b,a-q*b];[t,s]=[s,t-q*s]}return(t%M+M)%M}
let survivors=Array.from({length:32768},(_,i)=>8*i+4);
for(let L=18;L<=22;L++){
 const MM=p2[L],T=36+L,invA=inv(A%MM,MM),res=[],limit=Array.from({length:T+1},(_,r)=>{let k=0;while(p3[r]*p2[k+1]<=p2[T])k++;return p3[r]>p2[T]?-1:k});
 let direct=0,join=0,reverse=0,nodes=0;
 if(L>18)survivors=survivors.flatMap(r=>[r,r+2**(L-1)]);
 for(let r of survivors){
 let m=(BigInt(r)+5n)*invA%MM,origin=B*m-5n,x=A*m-5n,y=x-2n,z=x-5n,ox=0,oy=0,oz=0,known=false;
 for(let t=1;t<=L;t++){
 if(x&1n){x=(3n*x+1n)/2n;ox++;}else x/=2n;
 if(y&1n){y=(3n*y+1n)/2n;oy++;}else y/=2n;
 if(z&1n){z=(3n*z+1n)/2n;oz++;}else z/=2n;
 if(A*p3[ox]<B*p2[t]&&x<origin){direct++;known=true;break;}
 if((ox===oy&&x===y)||(ox===oz&&x===z)){join++;known=true;break;}
 }
 if(known)continue;
 let O=24+ox;
 function f(v,j,e){nodes++;let rem=O-j;
 if(e<=limit[rem]&&v<origin)return true;
 if(!rem||v%3n===0n||e+rem>T||p2[rem]*(v+1n)>=p3[rem]*(origin+1n))return false;
 for(let a=v%3n===1n?2:1;e+a+rem-1<=T;a+=2)if(f(((v<<BigInt(a))-1n)/3n,j+1,e+a))return true;
 return false;
 }
 if(f(x,0,0))reverse++;else res.push(r);
 }
 console.log(L,survivors.length,direct,join,reverse,res.length,nodes);survivors=res;
}
```

To reproduce weights, replay the H14 initial ternary bank of Hadamard (linked above), tally U by residue modulo3^8, and replay the H8 conditional bank as written. After each parent finishes, record the sum of its remaining weight array. Sort numeric ascending; the exact 310th weight is 1,781,205. No float arithmetic is required except displaying the final rational coverage.

## Three archive transfers

- [Zeckendorf deepest-atom law](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/zeckendorf-carry-stack-superlacunary-and-deepest-atom-law.md): nested cylinders have disjoint immediate children. Here the old-certified cylinder is permanently removed and only its surviving siblings are refined, preventing double charges. We use the exact nesting, not its irrational lacunarity theorem.
- [Integer tetrahedral frieze Pell gap](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/integer-tetrahedral-frieze-sharp-pell-gap.md): a real ratio misses the integral extra product Q. Here v+1 is the exact affine height correction, and the comparison is cross multiplied before pruning. No Pell identity is assumed for Collatz.
- [Mondrian anchored seam chain budget](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/mondrian-anchored-binary-seam-antichain-and-grid-budget.md): the chain budget yields extremal rank filling. Here the weighted count fills smallest weights to obtain a worst-case joint removal over all compatible child assignments.

Further work: move from the current four-digit refinement to the actual per-parent continuation counts, then condition ternary repairs on new binary endpoints. Need a full renewal theorem, not an asymptotic coverage percentage, and a method for other ascent profiles.
