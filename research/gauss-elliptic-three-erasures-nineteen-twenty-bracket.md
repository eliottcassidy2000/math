# Three whole-lane erasures: a 19–20 bracket for the nine-CM bank

Building on [Euler's 18–25 bracket](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md), the minimum is **19 or 20**. A rank-nine bank of 18 forces a nine-vertex triangle decomposition that fails. A shortened and punctured binary Golay board supplies a verified 20-lane bank. This concerns determination by cofinite exact trace streams, not BSD.

## Lower bound

Use the binary generator matrix G, with its nine named CM coordinates as basis rows. The full code has minimum nonzero weight at least 4, and for each named row r every codeword c outside span(r) has at least four ones outside the support of r. These are precisely the generator and CM hyperplane span requirements after three lane deletions.

For a length-n, rank-d generator, a parity check H has rank m=n−d. If a named row has support of size w, its check columns form a circuit of rank w−1: a smaller relation would give a nontrivial word supported on that row. The images of the remaining columns in the quotient by the circuit span are nonzero, distinct and contain no additive triple, because removal of any three outside coordinates must preserve the CM hyperplane rank. In a binary space of positive dimension h a triple-free set of nonzero points has size at most 2^(h−1): translating the set by one of its members gives a disjoint set. Here h=m−w+1.

At n=18,d=9, w≥6 would leave h≤4 and hence at most eight outside points, whereas preservation of rank eight after three deletions requires at least eleven. Each row therefore weighs four or five. A weight-four row must be disjoint from all other rows by the outside-weight requirement. Removing that row and its four private columns would give a 14-column bank for eight remaining named rows. There m=6 and each row weighs at least four, so its outside quotient has dimension at most three, supporting at most four points rather than the required ten. Thus all nine rows have weight five and meet pairwise in at most one lane.

There are 45 ones across the 18 lanes. The sum of binomial(degree,2) is at least 36 by convexity, with equality only for nine degree-two and nine degree-three lanes. It is at most binomial(9,2)=36, since any pair of rows meets at most once. Therefore every pair meets once. Each row participates in exactly two degree-two lanes and three degree-three lanes by counting its eight neighbors. Regard the former lanes as the edges of a 2-regular graph on nine row names; the latter are a triangle decomposition of its complement. There are only four possible cycle partitions. The exact replay below counts their decompositions on a fixed labeled leave of each type.

| Cycles of leave | Completions | Generator rank | Smallest CM outside weight at full rank |
|---|---:|---:|---:|
| 9 | 2 | 9 | 2 in both |
| 6+3 | 6 | 8 | — |
| 5+4 | 0 | — | — |
| 3+3+3 | 12 | 7 | — |

Any smaller valid bank could be enlarged to 18, so this excludes every smaller length too.

## Upper bound and exact replay

Use the cyclic length-23 Golay generator x^11+x^9+x^7+x^6+x^5+x+1, append parity, shorten at zero-based positions 0,1,2 and puncture position 3. Nine independent eligible rows give the lanes listed below. The replay directly checks all nonzero characters and the nine outside distances, so the upper bound does not require accepting a Golay-code classification.

```js
const pc=n=>{let s=0;for(;n;n&=n-1)s++;return s;};
const span=C=>{let A=new Set([0]);for(const c of C)for(const x of [...A])A.add(x^c);return A;};
function gaps(C){
 let d=100,e=100;
 for(let u=1;u<512;u++){
  const wt=C.filter(c=>pc(u&c)%2).length;d=Math.min(d,wt);
  for(let i=0;i<9;i++)if(!(u>>i&1))e=Math.min(e,C.filter(c=>!(c>>i&1)&&pc(u&c)%2).length);
 }
 return [d,e];
}
const key=(a,b)=>9*Math.min(a,b)+Math.max(a,b),E=[];
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)E.push(key(a,b));
const M=new Map(E.map((x,i)=>[x,1n<<BigInt(i)])),all=(1n<<36n)-1n;
const seen=[];
for(const lengths of [[9],[6,3],[5,4],[3,3,3]]){
 const pairs=[];let p=0;for(const l of lengths){for(let j=0;j<l;j++)pairs.push(key(p+j,p+(j+1)%l));p+=l;}
 const leave=pairs.reduce((s,e)=>s|M.get(e),0n),tri=E.map(()=>[]);
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){
  const es=[key(a,b),key(a,c),key(b,c)],s=es.reduce((s,e)=>s|M.get(e),0n);
  if(s&leave)continue;for(const e of es)tri[E.indexOf(e)].push([s,(1<<a)|(1<<b)|(1<<c)]);
 }
 const Q=pairs.map(e=>(1<<(e/9|0))|(1<<(e%9))),result=[];
 function go(s,R){
  if(!s){
   const C=Q.concat(R),r=Math.log2(span(C).size);
   result.push([r,r===9?gaps(C)[1]:0]);return;
  }
  let A=null;for(let j=0;j<36;j++)if(s>>BigInt(j)&1n){
   const rows=tri[j].filter(([m])=>(m&s)===m);
   if(A===null||rows.length<A.length)A=rows;
   if(!A.length)return;
  }
  for(const [m,t] of A)go(s^m,R.concat(t));
 }
 go(all^leave,[]);seen.push(result);
}
const counts=[[9,2,2],[8,0,6],[0,0,0],[7,0,12]];
seen.forEach((R,i)=>{const [r,d,n]=counts[i];if(R.length!==n||R.some(x=>x[0]!==r||x[1]!==d))throw Error("lower");});
const cols=[117,14,140,280,463,21,305,134,99,178,11,98,84,168,336,160,320,128,256,265];
if(new Set(cols).size!==20||cols.some(x=>x===0)||gaps(cols).some(d=>d<4))throw Error("upper");
console.log({seen,distance:gaps(cols)});
```
