# Two ordinary deck reads decode the indexed-invisible tournament quartet

**PROVED.** For the wrapped strong family built from Fermat's four seven-vertex seeds, two scalar reads of *ordinary induced-subtournament counts* recover the entire ordered module word. One is the total count of transitive subsets. The other is a fixed small weighted sum of odd transitive crowns over specified seven-vertex motifs. The decoder works at every word length, uses no named vertices, and extends to any finite alphabet of strong seeds of equal size. It does not bound the deck size needed to extract these totals.

The starting point is [Fermat's indexed-invisible quartet](https://github.com/eliottcassidy2000/math/commit/b947fe2b3a4bfa50bc338f581e9d2f20c5c62f25) and [Lagrange's binary cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef). The order-sensitive crown method was introduced in the parallel binary-cube discussion and led to [sharp source/sink jet budgets](https://github.com/eliottcassidy2000/math/commit/9c1e0fa042ed085ffa9227f8d162bf0709e135f4); here use two evaluations rather than peeling from the full crown polynomial. [Littlewood-polynomial depth obstructions](https://github.com/eliottcassidy2000/math/commit/3c6c0e6f0a751d68a8d63eb2eadb41e8f4546894) remain relevant when only small crowns are allowed.

## Two transfer reads (proved)

Fix a finite library H_0,...,H_(s−1) of pairwise nonisomorphic strong tournaments, all on m≥3 vertices. Write
```
P_h(x) = sum of x^|S| over transitive induced subsets S of H_h,
```
including the empty subset. For a module word h_1...h_k, form the transitive join B with earlier modules beating later modules, then wrap B in the directed triangle B→u→v→B. Thus the full board is strong. Write P_B(x)=product_j P_(h_j)(x), and let T(x) be the transitive-subset polynomial of the full wrapper. Then
```
T(x) = (1+2x) P_B(x) + x^2.
```
A transitive subset can use neither or only one of u,v, with arbitrary transitive core subset. It can use both only when the core is empty.

For each type h, let C_h(x) count induced copies of a transitive crown beating a single strong core of type H_h, using x for each crown vertex. These are ordinary deck entries, because the strong core is the unique nonsingleton strongly connected component of such a motif. If a strong m-subset is wholly in B it lies within one module, where its size forces it to be the whole module. Otherwise it must include both u and v to be strong. No vertex beats both, so these cross-wrapper copies contribute only a constant K_h. For a core in module i, all possible crown vertices lie in earlier modules, with v optional. Therefore
```
C_h(x) = K_h + (1+x) sum_{i:h_i=h} product_{j<i} P_(h_j)(x).
```
In particular C_h(-1)=K_h removes the crossing contaminant without classifying it. At x=1 the sum of the **odd-size** crown counts is exactly (C_h(1)−C_h(-1))/2. No knowledge of a wrapper labeling is needed to read either statistic off the deck.

## Two scalars and the exact mixed-radix inverse

Fix a positive integer t and set a_h=P_h(t). Sort the library in nonincreasing a_h order; in this order give each type its digit w_h=h, starting at zero. Choose t large enough that min a_h≥s (always possible since P_h(t)≥1+mt). On the full wrapped board read only T(t) and the weighted crown contrast
```
Q = sum_h w_h [C_h(t)−C_h(−1)]/(1+t).
```
The first read gives P=(T(t)−t^2)/(1+2t)=product_i a_(h_i). The second gives Q=sum_i w_(h_i) product_{j<i} a_(h_j). Equivalently the ordered product of integer matrices [[a_h,w_h],[0,1]] has top row (P,Q).

For the preceding word (P_0,Q_0) and last symbol h, Q/P=(w_h+Q_0/P_0)/a_h. By induction 0≤Q_0/P_0<1, since w_h+1≤a_h. Consequently the ratio lies in the half-open interval [h/a_h,(h+1)/a_h). These intervals are disjoint: the a_h are nonincreasing. The last letter is therefore recovered with integer inequalities. Undo it by setting P_0=P/a_h, Q_0=Q−w_h P_0. Repeat until P=1; positivity of every base means the process also recovers the length. Zero digits are allowed and do not create ambiguity. This is a true order read even when several seed types have the same base.

At t=1 and a_h≥s, the first scalar is the unweighted total transitive-subset count (including empty), while Q is a nonnegative weighted count of odd transitive crowns. For Fermat's seeds in mask order 556,697,1192,1193 the bases are **67,66,65,65** and the weights are **0,1,2,3**. If A,B are the first two types, AB and BA both give T(1)=13,267; their weighted crown reads are 67 and 1. The two equal-base types are also separated: CD and DC have Q=197 and 133. The encoder is exact for unbounded k with BigInt arithmetic. It is not an efficient algorithm for obtaining these deck counts from an arbitrary unstructured tournament, nor a claim that small decks always suffice.

One may also obtain a vector decoder by setting Q_h=(C_h−C_h(-1))/(1+x). The constants Q_h(0) give the multiset of types. At each step the degree of the last prefix product is strictly larger than any earlier prefix degree, because each P_h has positive degree. This identifies the last type from the vector; subtract the known last prefix product (determined by the previous multiset) and recurse. The two-scalar version avoids reading all these polynomial coefficients.

## A nested family needing just one scalar

If all bases are the same a, then Q alone is the ordinary base-a integer with digits w_(h_i) from least to most significant in forward slot order. The total vertex count supplies the word length, including zero digits at the end. A constant base can be built without sacrificing the collision: take the 24 inner boards obtained by wrapping each permutation of the four seven-vertex seeds. Each inner board has 30 vertices, is strong, has the same score list and indexed fingerprint by the quartet's substitution law, and has the same total transitive count

`a=3·67·66·65²+1=56,048,851.`

The first decoder distinguishes all 24 permutations, so these inner boards are pairwise nonisomorphic. Now use them as 30-vertex seeds and wrap an arbitrary length-k word of them again. For a fixed k this gives 24^k different strong boards on 30k+2 vertices with one full indexed fingerprint and one score list. A single weighted odd-crown read over their 30-vertex core types with digits 0,...,23 gives their ordinary base-a integer and decodes every slot. This is a two-level tournament construction, not a statement that one small unweighted card is enough.

## Three archive draws

- [March inter-dimensional polynomial transfer](https://github.com/eliottcassidy2000/math/commit/c80da56a61adf08a354e361b5f87daef89559c62) suggested that distinct evaluation points can keep distinct information. Here +1 counts usable crowns and −1 cancels the crossing-only constant rather than presuming the original transfer is lossless.
- [July universal substitution products](https://github.com/eliottcassidy2000/math/commit/75daf6a12f3ab210dcd18e9de6f1dc077ce6f509) suggests using the exact transitive join for multiplicativity while treating the cyclic wrapper as a separate boundary term.
- [October source-free and Hasse deletion lattices](https://github.com/eliottcassidy2000/math/commit/f45d105d129b6933623e0b3b6405c62a80dea6a2) suggest detecting a strong core intrinsically instead of marking vertices. The crown has only singleton strong components; the unique nonsingleton component identifies what the weighted deck count is reading.

The arithmetic interval decoder and matrix product are an explicit structural dictionary for this tournament family. They do not identify a general tournament from walking masks and do not construct an absolute shtuka.

## Exact replay

Decode all 5,461 words through length six, including the empty word, whose scalar pairs are all distinct. Independently enumerate transitive subsets and crown copies on all 20 nonempty wrapped boards through length two, with 20,160 labeled seven-vertex motif encodings.

```js
const seeds=[[88,33,3,6,14,29,62],[114,40,3,5,14,28,62],[80,73,3,5,14,31,60],[82,72,3,5,14,31,60]],m=7;
function poly(a){
 const c=Array(a.length+1).fill(0n);
 for(let s=0;s<2**a.length;s++){
  let t=s,j=0;
  while(t){const i=a.findIndex((w,k)=>(t>>k&1)&&(w&t)===(t^(1<<k)));if(i<0)break;t^=1<<i;j++;}
  if(!t)c[j]++;
 }
 return c;
}
const radios=seeds.map(x=>poly(x).reduce((a,b)=>a+b));
function QP(w){
 let Q=0n,P=1n;for(const i of w){Q+=BigInt(i)*P;P*=radios[i];}return [Q,P];
}
function reverseRead(total,Q){
 let P=(total-1n)/3n,res=[];
 while(P>1n){
  const c=radios.flatMap((a,i)=>{const w=BigInt(i);return w*P<=a*Q&&a*Q<(w+1n)*P?[i]:[];});
  if(c.length!==1)throw Error("digit "+[P,Q,c]);const i=c[0];
  if(P%radios[i])throw Error("radix");
  P/=radios[i];Q-=BigInt(i)*P;res.push(i);
 }
 if(Q!==0n)throw Error("remainder");
 return res.reverse();
}
function compose(w){
 const n=m*w.length+2,u=n-2,v=n-1,a=Array(n).fill(0);
 for(let i=0;i<u;i++){
  const k=Math.floor(i/m);
  a[i]|=seeds[w[k]][i%m]<<(m*k);
  for(let j=(k+1)*m;j<u;j++)a[i]|=1<<j;
  a[i]|=1<<u;a[v]|=1<<i;
 }
 a[u]|=1<<v;return a;
}
function isTrans(a,t){
 while(t){const i=a.findIndex((w,k)=>(t>>k&1)&&(w&t)===(t^(1<<k)));if(i<0)return false;t^=1<<i;}return true;
}
function enc(a,v){
 let j=0,b=0;for(let s=0;s<m;s++)for(let t=s+1;t<m;t++,j++)if(a[v[s]]>>v[t]&1)b|=1<<j;
 return b;
}
const iso=new Map();
for(let t=0;t<seeds.length;t++){
 let a=[];
 (function fill(mask){
  if(!mask){const h=enc(seeds[t],a);if(iso.has(h)&&iso.get(h)!==t)throw Error("duplicate motif");iso.set(h,t);return;}
  for(let j=0;j<m;j++)if(mask>>j&1){a.push(j);fill(mask^(1<<j));a.pop();}
 })((1<<m)-1);
}
function literal(w){
 const a=compose(w),n=a.length,top=(1<<n)-1,odd=Array(4).fill(0n),constant=Array(4).fill(0n),neg=Array(4).fill(0n);
 let total=0n;
 for(let s=0;s<=top;s++){
  if(isTrans(a,s))total++;
  const vs=[];for(let j=0;j<n;j++)if(s>>j&1)vs.push(j);if(vs.length!==m)continue;
  const type=iso.get(enc(a,vs));if(type===undefined)continue;
  let x=0;for(let i=0;i<n;i++)if(!(s>>i&1)&&(a[i]&s)===s)x|=1<<i;
  if(!x)constant[type]++;
  for(let z=x;;z=(z-1)&x){
   if(isTrans(a,z)){const h=z.toString(2).replace(/0/g,"").length;if(h%2){odd[type]++;neg[type]--;}else neg[type]++;}
   if(!z)break;
  }
 }
 return {total,odd,constant,neg};
}
function test(){
 let mod=0,actual=0;const pool=new Set();
 for(let k=0;k<=6;k++)for(let j=0;j<4**k;j++){
  const w=Array.from({length:k},(_,i)=>Math.floor(j/4**i)%4);
  const [Q,P]=QP(w),T=3n*P+1n;
  if(reverseRead(T,Q).join()!=w.join())throw Error("affine round trip");
  if(pool.has(T+":"+Q))throw Error("collision");pool.add(T+":"+Q);mod++;
  if(k>0&&k<=2){const z=literal(w);
   if(z.total!==T||z.odd.reduce((v,y,i)=>v+BigInt(i)*y,0n)!==Q)throw Error("literal");
   const terms=Array(4).fill(0n);let p=1n;
   for(const i of w){terms[i]+=p;p*=radios[i];}
   if(terms.some((x,i)=>x!==z.odd[i]))throw Error("core family");
   actual++;
  }
 }
 return {bases:radios.map(String),mod,actual,iso:iso.size};
}

console.log(test());
```
