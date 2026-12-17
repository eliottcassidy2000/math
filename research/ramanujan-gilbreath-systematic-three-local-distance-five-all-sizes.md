# Exact systematic three-local distance five, with an affine-plane construction

Start from [Gauss's two-local all-distance formula](https://github.com/eliottcassidy2000/math/blob/10dd7b32f898047914e78d90f7450051333fa2a6/research/gauss-gilbreath-systematic-two-local-all-fault-distances.md) and the [named-read syndrome atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9a0e5a8de2a40428acf0f4adfecf6ceeb01ae8db/abstract-concepts/named-read-fanin-syndrome-layers.md). Keep each of m direct reads, and let each added XOR touch at most three flags. Repetitions are permitted. The minimum number of **added** checks at distance five is
```
m:       1  2  3  4  5    m >= 6
checks:  4  6  7  7  8    ceil(4m/3)
```
In particular two wrong replies, or one wrong reply and two flagged erasures, are correctable at the same budget. The lower bound ceil(4m/3) counts four incidences at every flag. Each of the six sizes 6 through 11 attains it, as verified by the explicit tiny matrices below. Adjoining another six-flag component costs eight checks and preserves distance, giving every larger size and the ceiling exactly. The first five sizes are proved using an exhaustive search over syndrome columns; the largest infeasible search has only seven rows.

## Why the geometry works, independently of the six base matrices

Use the following generalization of Gauss's simplicity estimate: if each flag is on d−1 added checks and each pair of flags shares at most one added check, then distance is at least d. For a nonempty flipped set of size s, an added check touching u flipped flags contributes u modulo two, which is at least u−2 binom(u,2). Thus the total weight including direct reads is at least s+s(d−1)−2 binom(s,2)=s(d+1−s); for 1≤s<d this is at least d, and s≥d is already enough from the direct reads. This gives a literal incidence transfer rather than equating any two shared counts.

For nine flags use the nine points and twelve three-point lines of the affine plane over F₃. Every point has four lines and pairs intersect exactly once. For general d≥2, take three shores of q flags over F_q with q≥d−1, choose d−1 distinct offsets a, and use triples (x,x+a,x+λa) with fixed λ not 0 or 1. Any two points in different shores determine at most one triple; the third equation follows in particular from λ−1 being nonzero. Each flag occurs once per offset. This hits the lower bound with r=(d−1)q exactly. Taking disjoint copies for q equal to large enough powers of two and three proves equality for every sufficiently large multiple of three, at each fixed d, without searching for codes. This makes precise what carries from the archived [affine incidences and Petersen frieze](https://github.com/eliottcassidy2000/math/blob/31b2eb1caf1e510da80d2477b06b557cd2888118/05-knowledge/results/petersen_frieze_345_20261206/README.md): pair overlap controls small fault sets, not an integer ascent cost.

For the [new eighteen-read toll plateau](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) this yields 42 fixed systematic three-local reads protecting the actual all-on tape from two wrong replies, by choosing one representative per clause. The lower bound applies on the collapsed disjoint-clause subspace; requiring the direct reads means the eighteen selected individual reads are compulsory. The backward ascent sweep is a separate reuse of arithmetic state, not a consequence of this code.

## Exact replay

Syndrome columns are written as integer masks. The distance test enumerates only input differences of weight at most four. For the small impossibility cases, the recursive search enumerates unordered sets of distinct columns of weight ≥4, checks each newly complete difference, and discards branches exceeding the row capacity or the total incidence bound; ordering is harmless because input coordinates can be permuted.

```js
function w(x){let n=0;for(;x;x&=x-1)n++;return n}
function good(c,r){
 for(let i=0;i<r;i++)if(c.filter(x=>x>>i&1).length>3)return false;
 for(let u=1;u<1<<c.length;u++){
  let k=w(u);if(k>=5)continue;
  let v=0;for(let j=0;j<c.length;j++)if(u>>j&1)v^=c[j];
  if(k+w(v)<5)return false;
 }
 return true;
}
const C=[
 [4,[15]],[6,[15,51]],[7,[15,51,85]],[7,[15,51,85,106]],
 [8,[15,51,85,106,156]],[8,[166,51,232,209,92,15]],
 [10,[562,177,804,270,23,585,456]],
 [11,[356,165,106,1546,139,1300,1793,720]],
 [12,[537,928,1220,2122,92,1410,773,3120,2083]],
 [14,[579,4165,8233,13344,178,4632,2182,10756,1224,3344]],
 [15,[8248,24594,16468,6401,28680,6688,389,3078,643,1248,1352]]
];
for(const [r,c] of C){
 if(c.some(x=>x>=1<<r)||!good(c,r))throw Error("witness");
 let m=c.length;
 if(m>5 && r!==Math.ceil(4*m/3))throw Error("ceiling");
 if(m>5)continue;
 const R=r-1;
 function smaller(a,j,b){
  if(a.length===m)return true;
  for(let x=j;x<1<<R;x++){
   let k=w(x);if(k<4||b+k+4*(m-a.length-1)>3*R)continue;
   let A=[...a,x];if(good(A,R)&&smaller(A,x+1,b+k))return true;
  }
  return false;
 }
 if(smaller([],1,0))throw Error("smaller bank");
}
```
