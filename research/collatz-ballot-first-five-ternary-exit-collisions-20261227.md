# First ballot exit-address collision: exactly five double fibers at 22 odds and 34 steps

Use the positive shortcut T(x)=x/2 for even x, (3x+1)/2 for odd x. A ballot word of length k with a odd steps has 3^{A_t}>=2^t at every prefix t (A_t the number of odd steps so far). Write the zero-based odd positions i_1<...<i_a. Its carry is

    C = sum_{j=1}^a 3^(a-j) 2^i_j,
    T^k(x) = (3^a x+C)/2^k.

The usual finite parity cylinder and carry expression are classical (Lagarias, [1985 survey, equations (2.5)-(2.6) and Theorem B](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf)). The integer carry decoder is also classical (Lagarias, [1990 rational cycles paper, Corollary 2.1a](https://matwbn.icm.edu.pl/ksiazki/aa/aa56/aa5614.pdf)). The new result is the sharp first collision of the **reduced** ternary carry in the entire ballot chamber.

**Exact theorem (finite computer-assisted certificate below).** For a<=21, distinct marked ballot lists have distinct C modulo 3^a, even allowing variable horizons. At a=22, exactly five pairs of marked ballot lists have equal residues; every nontrivial fiber is double. All five are realizable with common horizon k=34. Among all finite ballot words of the same horizon and same odd count, no collision occurs at k<34. At k=34 there are exactly the same five pairs. Each pair gives positive physical starts separated by 4 which first meet at the indicated horizon. For every integer u>=0, translating both starts by 2^34 u translates their common endpoint by 3^22 u, with no earlier overlap even at unequal clocks.

## 1. High-lift pruning and deterministic decoding

At a>=2 the first two odd positions must be 0,1. Indeed the pre-jth-odd ballot condition is 2^i_j<=3^(j-1). Write b_j=floor(log_2(3^(j-1))) (compute via integers). If the horizon k is prescribed, also i_j<=k-a+j-1; intersect the upper bounds. These upper bounds increase strictly, so the all-upper list maximizes C. The all-odd earliest list minimizes C at 3^a-2^a. For a prescribed horizon the terminal ballot condition 3^a>=2^k is also necessary and sufficient together with the position inequalities: every zero run has its smallest prefix ratio just before the next odd, or at the end.

The integer carry representation is unique: its least 2-adic valuation gives i_1 since all later terms have higher valuation and the first coefficient is odd. Subtract that term and repeat. Thus one can reconstruct the marked list exactly from a candidate integer carry, rejecting when a position violates its upper bound or does not strictly increase, or a final remainder is nonzero.

Two modularly equal distinct carries differ by d*3^a with d nonzero. The common first two positions give equality modulo 4 (indeed their two initial parity flags match), hence d is a nonzero multiple of 4. In particular any larger carry must exceed min C+4*3^a. For any partial list prune when its current carry plus the all-upper remaining carry falls below this bound. For every surviving full carry, decode each candidate lower lift C-4j*3^a. This is exhaustive, not random sampling, and uses no logarithms or floating point.

For 2<=a<=20 the maximal carry is below this lower threshold, so there are no tests. At a=21 there are just 12 high candidates and 201 recursion nodes, and none decode. At a=22 there are 362 high candidates and 3,275 nodes; the five successes are below. The entire width is less than 8*3^22, so all fibers have at most two carries. The only fixed-horizon (k,a) cases with k<=34 which pass the easy range test are:

| k | a | full high candidates | collisions |
|---:|---:|---:|---:|
|32|21|12|0|
|33|21|12|0|
|33|22|66|0|
|33|23|1|0|
|34|22|362|5|
|34|23|162|0|
|34|24|1|0|

Thus the earliest odd count and earliest common horizon are separately sharp. This argument counts marked lists, not distinct words with extra trailing zeros on variable horizons.

## 2. Five physical merging cylinders

Every difference in the following table is exactly 4*3^22=125524238436. Let x be the smaller positive start in its residue pair modulo 2^34; the other one is x+4. The last column is their common state.

| larger carry | smaller carry | x | T^34(x) |
|---:|---:|---:|---:|
| 165490842749 | 39966604313 | 7435082747 | 13581056558 |
| 166780787837 | 41256549401 | 5348744187 | 9770112830 |
| 161465220221 | 35940981785 | 15257926651 | 27870404645 |
| 160921024637 | 35396786201 | 11843133435 | 21632881628 |
| 162145464701 | 36621226265 | 15231450875 | 27822043514 |

For example the first words are

    1101101101011011011010110110101101
    1111111111011100011111001100001100

The initial values of this pair are 7435082747 and 7435082751. Their common final value is 13581056558. The congruence x=-C_large/3^22 mod 2^34 determines the first state cylinder (division means modular inverse); replacing C_large by C_small shifts x by 4. Every prefix slope is >=1 and every prefix carry is nonnegative, so neither input drops below itself before the meeting, for any u>=0.

The word-independent carry residue C mod 3^a is not by itself the ternary exit address if k varies: actual exit residue is 2^(-k)C mod 3^a. Here both k and a coincide, so there is a genuine exit-address collision. The shared first two flags require that starting values be congruent modulo four; the gap four is therefore the least possible for this equal-count/equal-clock ballot merge problem. Every state in each cylinder is affine in u, and direct pairwise affine equality testing among the 35 by 35 states proves there are no earlier common states, including unequal clocks, for nonnegative integer u. Appending a common all-odd suffix to the marked lists extends a collision to every a>=22, with a suitable dyadic refinement for physical realization; it does not imply unbounded multiplicity at one address.

## 3. Full replay (BigInt; no stored census)

```js
function census(a,k=null){
 const P=3n**BigInt(a),min=P-2n**BigInt(a);
 if(k!==null&&(a>k||P<2n**BigInt(k)))return null;
 let ub=[],coef=[],tail=Array(a+1).fill(0n),path=[];
 for(let j=0;j<a;j++){
  let i=0;while((1n<<BigInt(i+1))<=3n**BigInt(j))i++;
  ub.push(k===null?i:Math.min(i,k-a+j));
  coef.push(3n**BigInt(a-1-j));
 }
 for(let j=a-1;j>=0;j--)tail[j]=tail[j+1]+(coef[j]<<BigInt(ub[j]));
 let tested=0,nodes=0,pairs=[];
 function decode(C){
  let arr=[],prev=-1;
  for(let j=0;j<a;j++){
   if(C<=0n)return null;
   let i=0,tmp=C;while(tmp%2n===0n){tmp/=2n;i++}
   if(i<=prev||i>ub[j])return null;
   C-=coef[j]<<BigInt(i);arr.push(i);prev=i;
  }
  return C===0n?arr:null;
 }
 function dfs(j,prev,C){
  nodes++;if(C+tail[j]<min+4n*P)return;
  if(j===a){
   tested++;
   for(let d=4n;C-d*P>=min;d+=4n){
    let low=decode(C-d*P);
    if(low)pairs.push({high:path.slice(),low,C,D:C-d*P});
   }
   return;
  }
  for(let i=ub[j];i>prev;i--){path[j]=i;dfs(j+1,i,C+(coef[j]<<BigInt(i)))}
 }
 if(a>=2)dfs(0,-1,0n);
 return {tested,nodes,pairs};
}
for(let a=2;a<=22;a++){
 const r=census(a);if(r.pairs.length!==(a===22?5:0))throw Error("odd count");
}
let first;
for(let k=1;k<=34;k++)for(let a=2;a<=k;a++){
 const r=census(a,k);if(!r)continue;
 if(r.pairs.length!==(k===34&&a===22?5:0))throw Error("horizon");
 if(r.pairs.length)first=r;
 if(r.tested)console.log(k,a,r.tested,r.pairs.length);
}
function eg(a,b){if(!b)return[a,1n,0n];let[g,x,y]=eg(b,a%b);return[g,y,x-a/b*y]}
const P=3n**22n,M=1n<<34n,inv=(eg(P,M)[1]%M+M)%M;
for(const {high,low,C,D} of first.pairs){
 let x=(-C*inv%M+M)%M,y=(P*x+C)/M;
 function orbit(x,w){
  let A=0,arr=[{c:x,m:M}];
  for(let j=0;j<34;j++){
   const e=Number(x%2n);
   if(e!==Number(w.includes(j)))throw Error("parity");
   A+=e;
   if(3n**BigInt(A)<2n**BigInt(j+1))throw Error("ballot");
   x=e?(3n*x+1n)/2n:x/2n;
   arr.push({c:x,m:3n**BigInt(A)<<BigInt(33-j)});
  }
  if(x!==y)throw Error("endpoint");
  return arr;
 }
 const p=orbit(x,high),q=orbit(x+4n,low);
 for(let i=0;i<=34;i++)for(let j=0;j<=34;j++){
  if(i===34&&j===34)continue;
  let A=p[i].m-q[j].m,B=q[j].c-p[i].c;
  if(A===0n?B===0n:B%A===0n&&B/A>=0n)throw Error("earlier overlap");
 }
 console.log(String(C),String(D),String(x),String(y));
}
```

## 4. Archive bridge and limits

- [Stable ternary spill shadow](https://github.com/eliottcassidy2000/math/commit/77dad32d691e66a818e6d7525495814d71ea5269): congruence determines integral reverse words at a fixed odd depth, not uniqueness; the present pair literally shares a terminal congruence class and two positive preimages.
- [First actual cooling-rail meeting](https://github.com/eliottcassidy2000/math/commit/1586710b886ff7c4ff210eb2dc7a6cf91876b0f8): affine state comparisons separate projected aliases from first physical overlap. Here every comparison is checked over an entire nonnegative source cylinder, with just one sign of Collatz.
- [Exact ballot occupancy bound](https://github.com/eliottcassidy2000/math/commit/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c): two-ended ballot survival controls visit upper bounds for any injective history; universal ternary injection cannot be substituted for that proof. One finite collision only refutes the proposed stronger injective address model and does not produce an infinite divergent orbit.
- [Midpoint Hall and incidence bound](https://github.com/eliottcassidy2000/math/commit/4be534787bcd4d087bb5ab85747dd404084cac28): the same named-versus-projected distinction appears in a different domain. An isolated modular collision is not a density theorem in either domain.

Ordinary Collatz and Gilbreath are open; the five merge gates are exact finite positive examples, not proofs of either conjecture.
