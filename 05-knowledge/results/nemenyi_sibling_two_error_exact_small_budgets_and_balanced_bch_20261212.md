# Two wrong sibling reports: a Mantel obstruction and balanced BCH banks

Use the [fixed sibling code dictionary](https://github.com/eliottcassidy2000/math/commit/487f633e9edcfea84cea507de63f81e840c6ee1b): for an even binary core of size n, e adaptive report replacements require a binary linear code of dimension n and distance at least 2e+1 containing the all-ones word. Repeated fixed probes count with multiplicity. Here are the exact two-replacement budgets at the first nine even orders:

| Core size | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probes | 10 | 12 | 14 | 17 | 19 | 21 | 23 | 26 | 28 |

The surprising obstruction is at eight labels: [ordinary binary codes of length 16 and dimension 8 can have distance five](https://www.codetables.de/BKLC/BKLC.php?q=2&n=16&k=8), but not if they contain the all-ones word. The obstruction is a triangle-free graph forced to have seven edges on five vertices. The same little obstruction also closes the length-20 candidate at twelve labels.

## Exact lower bounds

A code with all ones can be lengthened by repeating any coordinate without losing dimension, distance, or the all-ones word, so it suffices to exclude one less than the displayed length.

* With dimension two, a nontrivial word and its complement both weigh at least five. With dimension four at length 11, use an all-ones first generator and write the other three rows as columns u_i in F₂³. Every nontrivial Walsh sum of the column multiplicities has absolute value at most 1 and is odd, so by Parseval the squared multiplicities sum to (11²+7)/8 = 16. But distributing 11 copies among 8 bins gives a minimum sum of squares of 17.
* For the other four rejected lengths r=13,16,18,20, a least word has weight 5 or 6 by the binary Griesmer bound (distance 7 already requires r≥n+10). Puncturing on the support of a least word of weight d gives dimension n−1 and distance at least ceil(d/2), preserving the all-ones word: lift a residual word to the lighter of the two complements on the deleted support. If d=6, the residual code of length r−6 and redundancy at most 3 violates the ordinary radius-one Hamming bound in all four cases. If d=5, the residual has distance≥3. At r=13 its eight sites with redundancy three are too many. At r=18 the residual has length 13 and redundancy four; its distinct nonzero parity-check columns in F₂⁴ must sum to zero, which is impossible since they omit two of the fifteen nonzero columns.
* The remaining r=16 and r=20 have residual parity-check length 11 and 15, respectively, with redundancy four. The 15-column case is the full nonzero bank. The 11-column bank omits a zero-sum four-set, necessarily an affine 2-plane not meeting zero; by a change of check basis the omitted columns can be taken as 4,5,6,7 in bitmask notation. Thus both cases contain, as labeled check columns, the ordered subbank (1,2,3,8,9,10,11,12,13,14,15).

### The five-position residual lift obstruction

Let R be the residual code after deleting the minimum word of weight five. A lift gives a well-defined linear map φ:R→F₂⁵/⟨11111⟩, taking the five deleted coordinates modulo that minimum word. If a residual has weight 3 its image must have cheaper representative weight 2, and at weight 4 its image must be nonzero. When the whole residual all-ones word has image zero, these tests also apply after taking residual complements.

In the ordered subbank above, the words with bitmasks 7,25,42,75 lie in R (zero-extend them in the full-bank case). In their four-dimensional span, indexing combinations by four-bit masks, the seven masks {1,2,4,7,9,10,12} have weight 3. All other nonzero masks have weight 4, except mask 15 which has weight 7. The seven masks lie in the affine hyperplane where the dot product with mask 7 is 1, so no three sum to zero.

For the 11-column residual, mask 15 has complement of weight 4, and the residual all-ones word maps to zero. Thus φ is injective on the four-dimensional span. Its seven weight-two representatives yield seven distinct edges on five vertices. Three distinct weight-two representatives sum to zero in the quotient exactly when their edges form a triangle: their ordinary sum has even parity, so cannot be 11111. Their seven preimages are sum-free, contradicting Mantel's bound of six edges for a triangle-free graph on five vertices.

For the 15-column residual, φ could instead have kernel consisting of 0 and mask 15. Since mask 15 has dot product 1 with mask 7, none of the seven distinguished masks is 15 and no two differ by 15. The seven images would then be all seven nonzero vectors of a three-dimensional subspace, and all would have cheaper representative weight two. But every such subspace contains at least one coordinate class of representative weight one: the five coordinate classes sum to zero, so their images cannot all be the unique nonzero element of the one-dimensional quotient. This handles the remaining case.

At n=14, length 22 is again impossible by the same residual bound: a weight-five residual would have length 17 with just four parity checks, and a weight-six residual violates the radius-one bound with three parity checks. An all-ones code at n=16 cannot have length 25, since [even unrestricted binary linear [25,16] codes have distance at most four](https://www.codetables.de/BKLC/BKLC.php?q=2&n=25&k=16).

## Upper certificates

Each basis below starts with the all-ones row. The replay expands every word of each basis and checks minimum distance five. To turn it into physical spokes, remove the all-ones row and use each remaining column as the first n−1 coordinates of a spoke, with last coordinate zero.

    n=2,  r=10: [1023,31]
    n=4,  r=12: [4095,682,1228,2288]
    n=6,  r=14: [16383,31,865,1442,2532,4491]
    n=8,  r=17: [131071,313,626,1252,2504,5008,10016,20032]
    n=10, r=19: [524287,31,835,1317,2408,4548,8393,49315,82214,131242]
    n=12, r=21: [2097151,31,1571,2912,5091,9089,17030,33574,66119,131816,263087,524588]

At n=14 the replay gives a 23-coordinate generator. For n=16 use the primitive length-31 double-error checks (x,x³) in F₃₂. In the bit basis with irreducible modulus chosen by the replay, the five positions {1,2,6,16,21} have zero syndrome. Delete exactly these five columns. The remaining 26 columns still sum to zero and have rank ten; their distinct syndromes through weight two certify distance at least five. This is balanced shortening, not ordinary removal of arbitrary columns.

At n=18, take the [Chen length-33, dimension-23 code listed by CodeTables](https://www.codetables.de/BKLC/BKLC.php?q=2&n=30&k=20). Systematize its generator on the listed pivot columns, then order the check columns with the pivot coordinates first and the ten parity coordinates last. The full column sum is zero and columns 0, 1, 4, 23, 31 sum to zero in that order. Deleting them gives the verified 28-column bank below. The [ordinary [27,18] upper bound](https://www.codetables.de/BKLC/BKLC.php?q=2&n=27&k=18) rules out a shorter bank.

## A balanced BCH construction for any fixed error budget

For e≥1 put b=1+floor(log₂(2e)), B=2^b, and choose the least m≥b with n+em≤2^m−1. Let r be the least integer at least n+em congruent to −1 modulo B. Then a bank exists at that r, so in particular

    r ≤ n+em+B−1 = n+e log₂(n)+O_e(1).

Over F_(2^m), take check columns (x,x³,...,x^(2e−1)). Use a union of r+1 points in disjoint affine b-flats including the flat through zero, and discard the point zero. Any nonempty set of at most 2e distinct nonzero sites has nonzero syndrome: vanishing odd sums would imply vanishing even sums by Frobenius, and the first s power sums on s sites cannot all vanish by Vandermonde invertibility, since the sites are nonzero. Every coordinate of a check column has algebraic degree at most the binary digit count of its exponent, strictly less than b. Its sum on any affine b-flat is zero by the cancellation of monomials missing a variable. Thus the retained check columns sum to zero, and their rank is at most em. The kernel contains the all-ones word and an n-dimensional subcode containing it. The Hamming ball lower bound gives r≥n+e log₂(n)−O_e(1), so the leading redundancy is sharp with an additive constant for every fixed e. Neither claim settles the regime of a growing number of replacements or lower bounds for decoders using physical labels.

## Replay (Node.js)

```js

const bit=x=>31-Math.clz32(x),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const rank=a=>{const z=[];for(let x of a){while(x&&z[bit(x)])x^=z[bit(x)];if(x)z[bit(x)]=x;}return z.filter(Boolean).length;};
const xor=(a)=>a.reduce((x,y)=>x^y,0),minOdd=x=>Math.min(pop(x),5-pop(x));
function residual(n,omit){
 const col=Array.from({length:15},(_,i)=>i+1).filter(x=>!omit.includes(x)),r=col.length,full=(1<<r)-1;
 const basis=[full];
 for(let v=1;v<=full;v++)if(!xor(col.filter((_,i)=>v>>i&1))&&rank([...basis,v])>basis.length)basis.push(v);
 if(basis.length!==n-1||xor(col))throw Error('residual dimension');
 const d=n-2, C=Array.from({length:d+1},()=>[]),M=Array(1<<d).fill(0);
 for(let m=1;m<1<<d;m++){
  const w=xor(basis.slice(1).filter((_,i)=>m>>i&1)), h=Math.min(pop(w),r-pop(w));
  if(h<5)C[bit(m)+1].push([m,5-h]);
 }
 const count=Array(d+1).fill(0);let witness=null;
 function visit(j){
  count[j]++;
  if(j===d){if(!witness)witness=M.slice();return;}
  for(let x=0;x<16;x++){
   for(let m=0;m<1<<j;m++)M[(1<<j)+m]=x^M[m];
   if(C[j+1].every(([m,t])=>minOdd(M[m])>=t))visit(j+1);
  }
 }
 visit(0);
 return {n,r,col,basis,checkCounts:C.map(x=>x.length),count,witness};
}
console.log(residual(6,[1,2,3,4,8,12]));
console.log(residual(8,[4,5,6,7]));

function mod(a,b){for(let j;a&&(j=bit(a)-bit(b))>=0;)a^=b<<j;return a;}
function check(rows,N,n,d){
 if(rows[0]!==2**N-1||rows.length!==n||rank(rows)!==n)throw Error('basis');
 let m=N;for(let j=1;j<1<<n;j++)m=Math.min(m,pop(xor(rows.filter((_,i)=>j>>i&1))));
 if(m<d)throw Error('distance');
 return {n,N,m,rows};
}
const f=[];for(let g=256;g<512;g++)if(!mod(131071,g))f.push(g);
console.log(f.map(g=>check([131071,...Array.from({length:7},(_,i)=>g<<i)],17,8,5)));
const r=residual(6,[1,2,3,4,8,12]),R=r.r;
console.log(check([(1<<(R+5))-1,31,...r.basis.slice(1).map((v,i)=>(v<<5)^r.witness[1<<i])],14,6,5));
const A=[0,1,2,3,4,5,6,7,0,1,2,4];console.log(check([4095,...[0,1,2].map(j=>xor(A.map((v,i)=>(v>>j&1)<<i)))],12,4,5));
console.log(check([1023,31],10,2,5));

const extra=[[[524287,31,835,1317,2408,4548,8393,49315,82214,131242],19,10,5],[[2097151,31,1571,2912,5091,9089,17030,33574,66119,131816,263087,524588],21,12,5]];for(const x of extra)console.log(check(...x));
const seven=[1,2,4,7,9,10,12], B=[7,25,42,75];
for(let m=1;m<16;m++){
 const w=pop(xor(B.filter((_,i)=>m>>i&1)));
 if(w!==(seven.includes(m)?3:m===15?7:4))throw Error('Mantel certificate');
 if(seven.includes(m)&&!(pop(m&7)%2))throw Error('sum-free');
}
function gf(m){
 let f;for(f=(1<<m)+1;f<1<<(m+1);f+=2){
  let ok=true;for(let d=1;d<=m/2&&ok;d++)for(let x=1<<d;x<1<<(d+1);x++)if(!mod(f,x)){ok=false;break;}
  if(ok)break;
 }
 return (x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x>>m)x^=f;}return z;};
}
function BCH(n,e){
 const b=1+Math.floor(Math.log2(2*e)),B=2**b;
 let m=b;while(n+e*m>2**m-1)m++;
 const r=B*Math.ceil((n+e*m+1)/B)-1,t=gf(m),H=[];
 for(let x=1;x<=r;x++){
  let a=x,s=t(x,x),v=0n;
  for(let j=0;j<e;j++){v|=BigInt(a)<<BigInt(j*m);a=t(a,s);}
  H.push(v);
 }
 if(H.reduce((a,b)=>a^b,0n))throw Error('unbalanced');
 // For e=2, check all error syndromes of size at most two literally.
 if(e===2){const found=new Set([0n]);
  for(let i=0;i<r;i++)for(let j=-1;j<i;j++){const a=H[i]^(j<0?0n:H[j]);if(found.has(a))throw Error('syndrome collision');found.add(a);}
 }
 return [n,e,m,r];
}
for(let n=2;n<=200;n+=2)for(let e=1;e<=4;e++)BCH(n,e);
console.log([BCH(32,2),BCH(128,2),BCH(128,3)]);

console.log(check([8388607,31,4675,10371,12325,18474,33093,50187,65836,196743,267278,526603,1048778,2098214],23,14,5));
const F32=gf(5),gone=new Set([1,2,6,16,21]);
const C32=Array.from({length:31},(_,i)=>{const x=i+1;return x|(F32(x,F32(x,x))<<5);});
const left=C32.filter((_,i)=>!gone.has(i+1)), S=new Set([0]);
if(xor(left)||rank(left)!==10)throw Error('F32 shortening');
for(let i=0;i<left.length;i++)for(let j=-1;j<i;j++){const x=left[i]^(j<0?0:left[j]);if(S.has(x))throw Error('F32 syndrome');S.add(x);}

const chen=[855,263,241,901,829,749,431,473,451,333,417,125,649,531,551,763,151,91,62,922,2,4,8,16,32,64,128,512];
if(chen.length!==28||xor(chen)||rank(chen)!==10)throw Error('balanced shortening at n=18');
const CS=new Set([0]);for(let i=0;i<28;i++)for(let j=-1;j<i;j++){
 const x=chen[i]^(j<0?0:chen[j]);if(CS.has(x))throw Error('Chen syndrome collision');CS.add(x);
}

```
