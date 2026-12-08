# The sixth Fermat rung: what breaks, and what does not

Let M=F_5=2^32+1=641·6700417. The [extreme seam and its binary path labels](fermat257_path_mirror_field_tower_20261208.md) works without change at order 34. This note uses the factorization in two precise ways: a different physical tournament realizes it as a product, and a cyclic tournament on the path labels acquires a rooted affine symmetry impossible at any prime Fermat rung. These are different tournaments on different vertex sets.

## 1. Realize both factors, and then the factorization

**641 on eleven vertices.** Use the [literal O/Z/J compiler](../../session202/append-binary/dependencies/PHYSICAL_GRAMMAR.md). Start with 0→1 and root 0. An O newborn loses to every old vertex. A Z or J newborn beats just the current root; J also moves the root to the newborn. The chronological word OOZOZZJOJ gives the required board; the last J is the closing move. Its outgoing row masks, bit j meaning an arc toward j, are
    (1582,2044,2040,2032,2017,1984,1921,1793,513,1024,256).
Direct subset DP gives 641. Exactly **one** Hamilton path uses the marked arc 0→10; the other 640 avoid it. Thus even this factor has a literal single-exception presentation, but not the transitive two-run cube: one reversal from a transitive tournament would give 1 plus a power of two, never 1+5·128.

**6,700,417 on twenty-five vertices.** Take a transitive core in order, and one apex z. Its outgoing word toward the 24 core vertices is
    100110011001100110101010.
Every Hamilton path consists of one increasing core run with the apex at either end, or two increasing core runs separated by the apex. Write P for the old binary prefix value and b for the previous contact. Upon appending c, add P to the running tally if c=0; add 1−b if c=1; then replace P by 2P+c and b by c. Start with P=0,b=0,tally=1, and subtract the last b at the end. To check the formula, for a first run ending at core position i and a second beginning at j<i there are 2^(i−j−1) splits of the intervening vertices. The only possibility with i<j has adjacent i,j. The tally accounts for these two contributions and the end placements. The recorded word gives 6,700,417. It has a directed Hamilton cycle through the whole core in order and back through the apex. In particular it attains the **exact** cofactor for which the [older O/Z two-run study](session219_fermat_totient_chanpak_20261107/fermat/FERMAT_GRAMMAR.md) ruled out the two-run grammar and exhibited a multiple in a richer grammar. Neither witness is claimed smallest.

Their ordered join is a 36-vertex tournament of height M. It has two strong components and its Hamilton paths really are a Cartesian product. The resilient E_34 extreme seam also has height M, but is strong, has one Hamilton cycle, and cannot be such an ordered join. For a same-order comparison, add two singleton sources to E_34: the result still counts M, but its strong component orders are 1,1,34 instead of 11,25.

Even the path-cover response separates them. Their F(2) values at order 36 are
    factor join:       10,292,998,777,551,056
    padded seam:       14,824,230,230,291,456.
Here F(2) is the ordered two-bin cover count of the [seam recurrence](ten_vertex_quartet_seam_recursion_20261208.md). So one common outer wrap distinguishes them at the level of Hamilton totals. A factorization of H alone does not determine the module structure or how another seam acts.

## 2. An exact primality criterion for rooted affine symmetry

For an odd M, use the cyclic path-clock addresses Z/M, and orient all pairs by a single set of forward steps S containing exactly one of each {d,−d}, d nonzero. The rooted affine multiplier group is the subgroup of units preserving S. Its order is always odd: any involution in a tournament automorphism group would interchange the endpoints of some arc. Conversely any subgroup K of the units of odd order can be respected simultaneously. Each K-orbit of steps is disjoint from its negative (an odd-order permutation cannot send a nonzero d to −d), so select one orbit in each opposite pair. In particular the **largest attainable rooted multiplier group is the full odd part of the unit group**. Compare [Akin on circulant tournament automorphisms](https://arxiv.org/abs/1806.11241) and the [earlier prime-rung rigidity](../../01-canon/theorems/THM-871-fermat-rung-rigidity.md); no assertion about the whole automorphism group at composite order is needed.

Specialize to M=F_r.
- If F_r is prime, the unit group has order F_r−1, a power of two, so rooted affine rigidity is forced.
- If F_r is composite, every prime divisor p has an odd factor in p−1. Otherwise p=1+2^k; primality forces k a power of two (factor x^d+1 for any odd divisor d>1 of k). Then p would itself be a Fermat prime, impossible by pairwise coprimality of distinct Fermat numbers. Thus the odd part is nontrivial.
This proves the equivalence: **a Fermat number is prime if and only if every circulant tournament on that many cyclic addresses has trivial rooted affine multiplier group**.

At F5 the exact maximal order is 5·52347=261735. A concrete order-five multiplier is u=2787373473, with coordinates (357,1) modulo (641,6700417). It fixes the entire cofactor axis; on every 641-rail it fixes the zero coordinate and cycles the other 640 in exactly **128 pentagons**. In particular Euler's 641=1+5·128 is the literal orbit decomposition of the newly permitted odd coordinate. For this specific marked multiplier, the number of compatible labeled circulant orientations is 2^432176896: the nonzero displacement orbits number (q−1)+128q for q=6700417, they come in opposite pairs, and choices on those pairs are independent.

The old squaring clock still cannot tell prime from composite: 2^32=−1 modulo every nontrivial divisor of M, so multiplication by two has order exactly 64 on **each nonzero address**, including zero divisors. The distinction is not in the existence or length of the binary return. It is in the possibility of an **odd multiplier** on the CRT fibers. This is also separate from the physical mirror on Hamilton paths, which has many fixed paths; it is not a vertex automorphism of E_34.

## Exact replay (JavaScript)

```js
const check=b=>{if(!b)throw Error("failed")};
function rows(w){
  let A=[2,0],r=0;
  for(let c of w){
    let n=A.length;
    for(let i=0;i<n;i++)if(c==="O"||i!==r)A[i]|=1<<n;
    A.push(c==="O"?0:1<<r);if(c==="J")r=n;
  }return A;
}
function hp(A){
  let n=A.length,F=(1<<n)-1,D=Array.from({length:F+1},()=>Array(n).fill(0n));
  for(let i=0;i<n;i++)D[1<<i][i]=1n;
  for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(D[s][i]){
    for(let u=A[i]&~s;u;){let b=u&-u;u^=b;D[s|b][31-Math.clz32(b)]+=D[s][i];}
  }
  let H=D.map(r=>r.reduce((a,b)=>a+b,0n));H[0]=1n;return H;
}
const A=rows("OOZOZZJOJ"),H=hp(A);
check(A.join()==="1582,2044,2040,2032,2017,1984,1921,1793,513,1024,256");
check(H.at(-1)===641n);
let no=A.slice();no[0]^=1<<10;check(hp(no).at(-1)===640n);
let f=H.reduce((s,a,i)=>s+a*H[(H.length-1)^i],0n);
const b=[..."100110011001100110101010"].map(Number),n=b.length;
let P=0n,tally=1n,last=0;
for(let c of b){tally+=c?BigInt(1-last):P;P=2n*P+BigInt(c);last=c;}
check(tally-BigInt(last)===6700417n);
// Sum the one-apex formula on every subset of the spine:
// optional intermediate vertices have weight 1+2=3 in an inversion term.
let agg=2n**BigInt(n);
for(let i=0;i<n;i++){
  if(b[i])agg+=2n**BigInt(n-1-i)-2n**BigInt(i);
  for(let j=i+1;j<n;j++){
    let w=2n**BigInt(i+n-1-j);
    if(!b[i]&&b[j])agg+=w;
    if(b[i]&&!b[j])agg+=w*3n**BigInt(j-i-1);
  }
}
check(f===56884n && 2n*agg===180947169284n);
check(2n*agg*f===10292998777551056n);
check(4n*(2n**34n+2n*3n**32n-2n)===14824230230291456n);
const p=641n,q=6700417n,M=p*q,u=2787373473n;
function prime(x){for(let d=2n;d*d<=x;d++)if(x%d===0n)return false;return true}
check(prime(p)&&prime(q)&&M===2n**32n+1n);
check(u%p===357n&&u%q===1n&&u**5n%M===1n);
check((p-1n)*(q-1n)/(128n**2n)===261735n);
check((129n*q-1n)/2n===432176896n);
```
