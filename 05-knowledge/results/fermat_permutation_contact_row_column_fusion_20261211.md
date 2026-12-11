# Permutation contacts: a new balanced fusion and its exact row–column ledger

**Proved** for the marked contacts described here. Finite exhaustive erasure thresholds at sizes three and four. Not a universal classification for arbitrary nonbinary contacts.

This answers the nonbinary next case of [Lagrange's arbitrary binary fusion and exact covers](https://github.com/eliottcassidy2000/math/blob/f8fca556e91598357ee73103bf3aa2e2a2ce2cac/05-knowledge/results/lagrange_arbitrary_contact_palette_fusion_and_exact_cover_20261211.md). The carrier keeps actual variable supports of marked, individually distinct normalized linear factors, not just the number of factor slots. The example also distinguishes this fusion from [Hardy's linear binary contacts](https://github.com/eliottcassidy2000/math/blob/aaaa0c36c16970a4f29eaa536c1172e1e2f396b9/05-knowledge/results/hardy_linear_contact_palettes_fusion_and_code_distance_20261211.md).

## Contacts and all possible rows

Take n coordinates and n symbols, n>=2. Contacts are all permutation words pi in S_n. Cell (i,j) carries K_ij individually marked factors involving exactly the variables pi with pi(i)=j, all with nonzero weights on that support and constant term one. Fix the known total factor product and assume any factors with the same support are still individually distinct. A gluing partitions the factors into unordered product rows, one factor at every contact per row.

For a single row, its selected cells form an exact cover of the permutation contacts. One cell cannot be selected twice. Two cells occur in a common contact exactly when they have distinct coordinate indices and distinct symbol indices. Thus any set of selected cells lies in one coordinate line or one symbol line: once two cells share a coordinate and have different symbols, a third cell avoiding overlap with both must share that coordinate, and the argument with the axes exchanged is identical. Each cell lies in a contact, so in either kind of line one must choose the *whole* line. There are exactly 2n cover types, one for every coordinate and symbol. These are physical product rows; the coordinate-line and symbol-line readings usually differ.

With one factor per cell the fiber has exactly two gluings: the coordinate partition and the symbol partition. This holds at n=3 and n=4, despite every pairwise projection of the contacts being connected (it is the complete bipartite graph with its diagonal matching removed). Hence pairwise connectedness does not rule out a new global gluing, even at equal block sizes. In three symbols, deleting any one of the six contacts still preserves the two gluings, and all pair projections remain connected.

## Complete ledger for arbitrary nonnegative cell sizes

Let a_i be the number of coordinate rows of type i and b_j the number of symbol rows of type j. Cell occupancy is precisely K_ij=a_i+b_j. Conversely any such nonnegative integer solution yields a gluing with these rows. It exists exactly when all full contact bag sizes sum_i K_(i,pi(i)) are equal. Indeed comparing two permutations that swap just the two target symbols proves every 2-by-2 cross-difference is zero. Set B_j=min_i K_ij and A_i=K_i1−B_1, so K_ij=A_i+B_j with min_i A_i=0. The entire solution interval is

    a_i=A_i+t, b_j=B_j−t,  0<=t<=min_j B_j,  t integral.

The exact number of *unordered*, factor-marked gluings is therefore

    (∏_(i,j) K_ij!) Σ_t 1 / [∏_i (A_i+t)! ∏_j (B_j−t)!].

For a fixed t the numerator assigns the marked factors of a cell bijectively to all rows through that cell. Temporarily name rows within each type and then divide by the factorials of those type multiplicities; the action is free since all factors are distinct and each row covers all contacts. This gives the summand without a global labeling ambiguity. For K_ij=k constant the count simplifies to

    (k!)^(n(n−1)) Σ_(t=0)^k binom(k,t)^n.

For example k=2 gives 640 at n=3 and 73,728 at n=4. The new fusion is not a product of per-coordinate permutation registers; the integer t is a single shared transport parameter. This example is the opposite of Lagrange's unbalanced binary hostile, where constant bag sizes did not force a gluing.

## How many contacts must disappear before a new cover can occur?

Keep every cell represented by at least one remaining contact. For n>=4 all covers are still coordinate or symbol lines after erasing at most (n−2)! contacts. If fewer are erased, every formerly compatible cell pair still co-occurs. At equality a lost co-occurring pair consumes all its (n−2)! completions. Those completions have just the two assignments in common (the other n−2 assignments vary), so no other conflict is lost. Any non-line candidate must contain the two exceptional cells; at most one of their two cross-corners can join them, since the cross-corners still co-occur. Thus the candidate has size <=3 and can cover at most 3(n−1)! contacts, fewer than n!−(n−2)! for n>=4. Lines still have to be whole since every cell is represented.

At n=3 deleting one of the six contacts can remove correlations only between the three cells of the omitted permutation. A non-line candidate therefore contains two of those cells. Its only possible additional cells are the third omitted-permutation cell or one of the two cross-corners. Any two of these additional options still co-occur in a remaining contact, so at most one additional cell is allowed. The two compulsory cells each appear in only one remaining contact; an extra cell can cover at most two more. So no non-line set covers all five.

For an explicit general failure with k=1, exchange the color labels of cells (1,1) and (2,2) in the coordinate gluing. Keep the contacts containing both of these assignments or neither. Exactly 2[(n−1)!−(n−2)!]=2(n−2)(n−2)! contacts disappear. Every cell is still represented when n>=3: for cells compatible with both marked assignments, complete all three; if a cell precludes one marked assignment, complete avoiding the other; for either marked cell use both. This creates two non-line product rows at once, not just a candidate exact cover.

At n=3 and n=4 the stated failure size is **sharp**, respectively 2 and 8 erasures. The exact finite certificate below enumerates every non-line mask S, keeps all contacts meeting it in exactly one cell, and only accepts certificates when their union still covers the whole board. The minimum missing totals are 2 and 8, with 36 and 324 such masks at equality. Thus no smaller deletion can produce even one new cover, and the color exchange realizes actual new gluings at those totals. For n>=5 there is a gap between the proved robustness and this explicit failure.

## Independent finite replay

All 65 gluing checks below compute from actual contact exact covers, using the first contact to discern individual colors (no labeling factor divided out afterward). The erasure calculation tests all cell masks for orders 3 and 4.

```js
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
const pc=x=>x?1+pc(x&(x-1)):0;
function per(n){let a=[]; function f(i,S,M){if(i===n){a.push(M);return;}for(let j=0;j<n;j++)if(!(S>>j&1))f(i+1,S|(1<<j),M|(1<<(n*i+j)));}f(0,0,0);return a;}
function minErase(n){
 const P=per(n),full=(1<<(n*n))-1;
 const lines=new Set();
 for(let i=0;i<n;i++){let R=0,C=0;for(let j=0;j<n;j++){R|=1<<(n*i+j);C|=1<<(n*j+i);}lines.add(R);lines.add(C);}
 let best=P.length, winners=0;
 for(let M=1;M<=full;M++)if(!lines.has(M)){
  let bag=0,miss=0;
  for(const p of P)if(pc(p&M)===1)bag|=p;else miss++;
  if(bag!==full)continue;
  if(miss<best){best=miss;winners=0;}if(miss===best)winners++;
 }
 return [best,winners];
}
function count(K){
 const n=K.length,P=per(n),cap=K.flat(), A=P[0],C=Array.from({length:n*n},()=>[]);
 for(let s=1;s<1<<(n*n);s++)if(P.every(p=>pc(p&s)===1)){
  let i=Math.log2(s&A),ids=[];for(let u=0;u<n*n;u++)if(s>>u&1&&u!==i)ids.push(u);
  C[i].push(ids);
 }
 let order=[],ext=1n;
 for(let i=0;i<n*n;i++)if(A>>i&1){for(let j=0;j<cap[i];j++)order.push(i);cap[i]=0;}
 else ext*=fact(cap[i]);
 function f(k){if(k===order.length)return cap.every(x=>!x)?1n:0n;
  let tot=0n;for(const x of C[order[k]])if(x.every(i=>cap[i]>0)){
   for(const i of x)cap[i]--;tot+=f(k+1);for(const i of x)cap[i]++;
  }return tot;
 }return ext*f(0);
}
function closed(K){
 const n=K.length,B=Array.from({length:n},(_,j)=>Math.min(...K.map(r=>r[j]))),A=K.map((r,i)=>r[0]-B[0]);
 const V=K.flat().reduce((p,k)=>p*fact(k),1n);let tot=0n;
 for(let t=0;t<=Math.min(...B);t++)tot+=V/(A.reduce((p,a)=>p*fact(a+t),1n)*B.reduce((p,b)=>p*fact(b-t),1n));
 return tot;
}
let cases=0;
for(let mask=0;mask<64;mask++){
 let K=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>1+(mask>>i&1)+(mask>>(3+j)&1)));
 if(closed(K)!==count(K))throw Error("gluing");cases++;
}
if(count(Array.from({length:4},()=>Array(4).fill(1)))!==2n)throw Error("four");
console.log({cases:cases+1,r3:minErase(3),r4:minErase(4)});
```
