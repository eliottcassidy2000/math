# The fixed-first-five Pascal protocol cannot stay in the two windows

This answers the locality question left by [Lagrange's six distinct pooled reads](https://github.com/eliottcassidy2000/math/blob/b8af61ef0304ff18cbfd0e1163a4c8aea72190c5/research/lagrange-gilbreath-pascal-adaptive-pooled-noise.md), for the delayed protocol (five fixed questions and one contingent). [Weil's earlier-branching protocol](https://github.com/eliottcassidy2000/math/blob/08a5ee5f17a308b4751e7ce8feffa130d1b40e41/research/weil-gilbreath-pascal-six-adaptive-distinct-pooled-reads.md) and the [seven-short-interval protocol](https://github.com/eliottcassidy2000/math/blob/0202516b97c1a02aa02c6c3c98a81a52c510cd4b/research/euler-pascal-rise-clock-one-lie-adaptive-locality.md) are different strategies.

For k≥3 marked ones, distinguish the reference from every word of weight below k with one lie. In a bank of k+1 fixed pooled queries and one contingent query distinct from the bank, the initial marked restrictions are always the k singleton tests and their total parity. A single odd-answer outsider in the total-parity query suffices; if all outsiders are required to have even answer columns, exactly k+1 outsider classes are needed.

## Classification

Subtract the reference answers. The fixed bank must separate every bad word at distance at least two: on the honest prefix the reference still has its lie and can match either final answer. Pure deletions therefore map isomorphically onto the even-weight code of length k+1. If the reported prefix is e_i, the possible pure-deletion truth words e_i+e_j (j≠i) span that code. Thus the final repair must agree with the disputed form on the entire marked subspace. Denote the corresponding set of k deletion vectors by T_i.

An outside coordinate with even response column is represented by a marked vector c. Necessarily wt(c)≤1, or the single outsider with deletion c is bad and reads zero. Adding that outsider in a repair for e_i is possible only if every y in T_i has wt(y+c)≤1. Otherwise delete y+c and turn on just that outsider, making a bad word with true fixed response encoding y; it can mimic e_i and defeats the repair. Thus T_i must consist of the k nonzero neighbors within Hamming distance one of c. These sets are distinct for c=0 and the k singleton centers when k≥3.

If an outside coordinate has odd response column b, all k+1 even vectors b+e_j must correspond to deletions of weight at most one, or a one-outsider bad word reads e_j. Consequently these vectors encode exactly zero and the singletons, so b=e_a and the marked singleton codewords are e_a+e_j for j≠a. Hence check a is total parity and the other checks are singletons. Every odd column has the same position a, since a star of k edges has only one center. If there are no odd columns, every e_i branch must instead use an even outsider and T_i must be one of the k+1 distinct stars above. All must occur, which again forces singleton checks and total parity: these are the unique marked functionals taking value one on the corresponding bases T_i.

Conversely assign each outsider to any of six types for k=4 (k+2 generally): even image zero, even image e_j, or odd column at the total-parity check. A bank works iff there is an odd type present or every even class is represented. Indeed a bad word deletes r marks and introduces fewer than r outsiders. Its effective marked difference y is obtained by adding in the even images. The fixed response is the even encoding of y plus the parity of the number of odd outsiders times e_a. Weight zero or one would force wt(y)≤1, with wt(y)=0 in the even case and at least one odd outsider in the odd case; both contradict r exceeding the outside count.

After a single discrepancy, a bad word must have true response e_i+e_j, hence y has weight at most two and the count of odd outsiders is even. Two or more odd outsiders would give r≤2+(number of even outsiders), impossible; hence none occur. An even outsider of the class for i also cannot occur. For a singleton check i, such an outsider cancels the marked i in y, leaving weight at most one before adding all other images. For the total parity check y is a singleton and the matching even image is zero. In either case r would be no greater than the outside count. Therefore every repair is the disputed form plus a nonempty subset of the matching even class and/or odd class. Necessity for the even classes was already proved with one outsider, and odd outsiders are free. This classifies the physical masks without assuming the full bank is even.

## Locality and the twelve-cell calculation

The actual marked toggle set is {2,3,4,12}, with one-based indices. To compute a raw probe's marked restriction, evaluate it on the Pascal transforms of the marked singleton displacements. Raw positions 1–4 do not see toggle 12. In raw positions 9–12, toggles 4 and 12 each appear exactly at position 12, so no pool in that window separates them. The obligatory singleton restriction for toggle 12 therefore fits in neither window. The exhaustive replay below uses the transpose in the other direction, to implement a specified toggle query as a raw mask.

With span defined as max(raw position)−min(raw position)+1, exhaustive evaluation of the classified banks gives **9** as the minimum maximum span, **27** as the minimum worst-branch sum of spans, and **14** as the minimum worst-branch sum of raw-coordinate incidences. These are separate objectives. The raw bank [3,5,15,2056,2048] (bit masks, low bit at position 1) with respective repairs [2,4,14,2312,2064] jointly attains maximum span 9 and incidence 14. This is a finite observation theorem, not a new prime-adjacency fact.

```js
const M=[1,2,3,11], O=[0,4,5,6,7,8,9,10], pop=x=>x?1+pop(x&(x-1)):0;
const P=Array.from({length:4096},(_,x)=>{
 let y=0;
 for(let i=0;i<12;i++)if(x>>i&1)
  for(let j=i;;j=(j-1)&i){y^=1<<j;if(!j)break;}
 return y;
});
const span=x=>32-Math.clz32(x)-(31-Math.clz32(x&-x));
const S=P.map(span), W=P.map(pop), best=[Infinity,Infinity,Infinity];
let count=0;
for(let a=0;a<6**8;a++){
 let C=[0,0,0,0,0,0],b=a;
 for(let j of O){C[b%6]|=1<<j;b=Math.floor(b/6);}
 if(!C[5]&&C.slice(0,5).some(x=>!x))continue;
 count++;
 let Q=M.map((j,i)=>1<<j|C[i]);
 Q.push(Q.reduce((x,y)=>x^y,0)|C[5]);
 let u=0,v=0;
 for(let i=0;i<5;i++){
  let s=Infinity,w=Infinity,B=C[i]|C[5];
  for(let z=B;z;z=(z-1)&B){
   s=Math.min(s,S[Q[i]^z]); w=Math.min(w,W[Q[i]^z]);
  }
  u=Math.max(u,s);v=Math.max(v,w);
 }
 const d=[Math.max(u,...Q.map(q=>S[q])),
  u+Q.reduce((a,q)=>a+S[q],0),v+Q.reduce((a,q)=>a+W[q],0)];
 for(let i=0;i<3;i++)best[i]=Math.min(best[i],d[i]);
}
if(count!==1414991||String(best)!=="9,27,14") throw Error([count,best]);
```

## Two separated windows with rereads

The fully adaptive one-lie distinct-query result is independently [seven](https://github.com/eliottcassidy2000/math/blob/3424991074b53675fde10601870b970cdd90756c/research/hardy-gilbreath-pascal-two-window-seven-pooled.md), not six. A compressed check also settles the *reread-allowed* case with two lies. Projecting the 299 bad displacements onto raw windows 1–4 and 9–12 gives 93 distinct nonzero signatures. The minimum fixed distances B(1), B(2), B(3) are exactly 4, 6, 8, allowing repeated pools. Consequently by the [reference-bank feedback lemma](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md), the adaptive budgets in these windows are **7+e** at one lie and **10+e** at two lies with e announced erasures. The two-lie statement does not settle distinct probes.

For example a distance-three bank in compressed raw masks (low nibble = positions 1–4, high nibble = 9–12) is [2,5,8,128,160,208,15,15]. This check needs only sorted multisets, and replaces the adaptive lower-bound tree by an 8-bit signature enumeration.

```js
const pop=x=>x?1+pop(x&(x-1)):0, mark=2062, Z=new Set();
for(let x=0;x<4096;x++)if(pop(x)<=3){
 let y=0;
 for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){
  y^=((x^mark)>>j&1)<<i;
  if(!j)break;
 }
 Z.add((y&15)|((y>>4)&240));
}
if(Z.size!==93||Z.has(0))throw Error("signature projection");
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(x=>[x,x<<4]);
const H=Q.map(q=>Array.from(Z).reduce((a,x,i)=>
 a|((pop(q&x)&1)?1n<<BigInt(i):0n),0n));
const all=(1n<<BigInt(Z.size))-1n;
function exists(D,n){
 // A[j]: signatures that have been hit at most j times.
 function f(A,k,start){
  if(!A[D-1])return true;
  if(!k||(D>k&&A[D-k-1]))return false;
  for(let i=start;i<30;i++)
   if(f(A.map((x,j)=>(x&~H[i])|(j?A[j-1]&H[i]:0n)),k-1,i))
    return true;
  return false;
 }
 return f(Array(D).fill(all),n,0);
}
for(let D=1;D<=3;D++)
 if(exists(D,2*D+1)||!exists(D,2*D+2))throw Error(D);
```

## Delayed feedback plus fan-in three

With all five opening queries fixed, imposing fan-in at most three leaves **one opening bank**, up to order. Its raw masks are [3,5,14,2056,2184]; their sizes sum to 12 and the worst repair adds 3, for **15 incidences**. The minimum number of raw sites used across the full policy is **seven**, uniquely {1,2,3,4,5,8,12}. Earlier feedback gives [13 incidences on only six sites](https://github.com/eliottcassidy2000/math/blob/d7f61c0a8485ff2e7466aa7c979b1ecbd0d228c1/research/erdos-gilbreath-six-adaptive-raw-triples-original-pascal.md), so delay costs two incidences even allowing all twelve raw sites.

To replay uniqueness, in the 6⁸ loop above discard a bank if any W[q]>3, and keep it only if for each i some nonempty subset z of C[i]|C[5] has W[Q[i]^z]≤3. Exactly one remains. Its full repair lists in raw mask order are [33,48,18], [65,80,20], [134,164,194,224,104,74,44], [2176], [2048,2065,2082,2116]. Of the 252 transversal choices, exactly two attain seven raw sites, both on mask 2207. One choice is [18,20,134,2176,2048]; it passes all 2,100 reference/bad and lie-position pairs with the lower-triangular displacement transform. This is a restriction on delay, not a lower bound for earlier feedback.

## A terminal rival forces crossings without a budget search

[Heraclitus found two crossings](https://github.com/eliottcassidy2000/math/blob/655c3a3647ffef49f53d72525fce3816e8d04800/research/heraclitus-gilbreath-pascal-two-window-pooled-feedback-sharp-seven.md#adding-site-5-lowers-fan-in-but-not-crossings-at-the-sharp-incidence-budget) on the six-site, fan-in-three, 13-incidence fixture, with site 12 alone on the right. The two-crossing lower bound in fact survives **arbitrarily many attempts, arbitrary incidence, and arbitrary fan-in**, so long as physical queries are distinct and site 12 remains the only site on its shore.

Delete just marked toggle 12. This is a genuinely bad word. Its raw displacement is exactly the singleton at site 12, because the last column of the lower-triangular Pascal matrix is that singleton. Only queries containing 12 distinguish this rival. Give truthful common reports on all other queries. On the distinguishing queries, erase the first e, and then give t reports that match the reference and t that match the rival. Both remain viable until another distinguishing query is made. There must be a branch with at least 2t+e+1 distinct queries containing 12, independent of how much early feedback or reach is available. At most one of them is wholly inside the single-site right shore. So **at least 2t+e crossings** are necessary. In particular no larger budget can buy down the one-lie crossing count from two on either named fixture. The existing six-site tree attains two with one lie and no erasures.

If the right shore contains r accessible sites including 12, at most 2^(r−1) wholly right-hand XOR masks contain 12. The same witness gives the general lower bound max(0,2t+e+1−2^(r−1)). With fan-in cap f, replace 2^(r−1) by the sum of binomial(r−1,j) for 0≤j≤f−1. These are exact for discrimination against this single rival when enough permitted distinct local and crossing masks are available; they need not be tight against the whole bad family.
