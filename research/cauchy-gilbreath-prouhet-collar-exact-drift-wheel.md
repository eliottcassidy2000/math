# The six-cell Prouhet collar: exact joint wheel and mandatory drift factors

[Lagrange's six-cell collar](https://github.com/eliottcassidy2000/math/blob/f0e4b8148df7ce346cc863361ece74d1c0c906d0/research/lagrange-gilbreath-prouhet-six-cell-apex-collar.md) preserves the difference at every depth while keeping dilation 3. Here I ask for the two complementary Prouhet tapes to have **one common starting phase** at that dilation, not just an individually admissible phase for each. The order of all their Prouhet signs drops out of the joint wheel. The remaining wheel is a constant-size calculation on a circle; in particular, it finds forced primes that do not appear in the block-start lower bound.

## The circle

Let m=2^r. The blocks are A,G or B,G, where A=(0,2,2,4,3), B=(0,2,3,2,4), and G=(4,2,2,0). The six-cell collar supplies the last G and the first two cells (0,2) of the next block. The pair together marks both choices at every block, regardless of its sign. Its total tape length is 9m+2. Use increasing half-offsets 3(Mi+a_i), M>=3. Modulo each odd prime p>=5, the dilation has no effect on covering all residues. If p divides M, the four levels already leave a missing residue.

Otherwise set t=(9M)^(-1) and c=9^(-1) modulo p. In normalized coordinates each of the at most 12 starts
```
S(t) = {ci+t a_i : 0<=i<9, a_i from (A,G) or (B,G)}
```
begins a length-m forward interval on Z/p. The starts 0 and c+2t get one more point each (possibly the same start). List the distinct starts in circular order. For a start x let g_x be the positive distance to the next start and let E_x be 1 at either extended start and 0 otherwise. Then the number of uncovered residues is precisely
```
sum_x max(0,g_x-m-E_x).
```
An earlier start cannot cover farther into this gap than x: every earlier interval is at most one point longer, and its start is at least one point earlier. These uncovered residues count the common allowable starting classes up to multiplication by a unit and negation.

Thus p is an unavoidable factor of M **iff** m>=H(p), where
```
H(p) = max_(t=1..p−1) max_(x in S(t)) (g_x−E_x).
```
At p=3 dilation already handles the wheel. Primes p>12m+2 cannot obstruct, because even the union uses at most twelve starts with m places each plus the two extra cells. Since prime moduli are independent, CRT shows *exactly* those forced factors are necessary locally: at every other prime up to the finite bound choose one surviving nonzero drift class. Then choose the starting phase at each prime. Obtaining consecutive-prime windows after composite-hole guards still requires Dickson.

## A bounded number of tests per prime

Regard t as a real number on (0,p), writing a start before reduction as (ci mod p)+a_i*t. Between crossings of two starts mod p or a start crossing zero, the circular ordering is constant. Each adjusted gap is affine in t and the extended-start mark is constant there; its maximum over the integers in that interval is at an endpoint integer. At a crossing we must also check the crossing itself if it is integral (the mark may coincide with another start). Thus test 1,p−1 and the integers immediately around each crossing. The intercepts belong to [0,p) and the slopes to [0,4], so winding differences −5 through 5 contain every crossing. This is independent of the rung and uses a number of residue evaluations bounded independently of p.

## Examples and replay

At four blocks, p=7 and p=11 must divide the drift as well as p=5. At eight blocks, p=11,13,17,19,29 must divide in addition to 5 and 7. In particular the block-start test requiring only p<=9 misses the factor 29 on that rung.

| r | blocks | forced primes >=5 | least common-wheel drift M>=3 |
|--:|--:|--|--:|
| 0 | 1 | none | 6 |
| 1 | 2 | 5,7 | 35 |
| 2 | 4 | 5,7,11 | 11,935 |
| 3 | 8 | 5,7,11,13,17,19,29 | 16,830,578,765 |

The minima test successive multiples of the displayed forced product and, for each prime up to 12m+2, require at least one uncovered residue. The breakpoint calculation was independently compared against a scan of all 14,206 nonzero drift residues at primes 5 through 401.

```js
const height = p=>{const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0];const mod=x=>(x%p+p)%p;let inv=1;while(9*inv%p!==1)inv++;const F=[...new Set(A.flatMap((a,i)=>[mod(i*inv)+","+a,mod(i*inv)+","+B[i]]))].map(s=>s.split(",").map(Number));const z=[F[0],F.find(([i,a])=>i===inv&&a===2)];const E=new Set([1,p-1]);for(const [a,b] of F)for(const [c,d] of F.concat([[0,0]]))if(b!==d)for(let n=-5;n<=5;n++){const t=(c-a+n*p)/(b-d);for(const u of [Math.floor(t)-1,Math.floor(t),Math.floor(t)+1,Math.floor(t)+2])if(u>0&&u<p)E.add(u);}let best=0,at=0;for(const t of E){const s=[...new Set(F.map(([a,b])=>mod(a+b*t)))].sort((a,b)=>a-b),ext=z.map(([a,b])=>mod(a+b*t));let v=Math.max(...s.map((x,i)=>mod(s[(i+1)%s.length]-x)-Number(ext.includes(x))));if(v>best){best=v;at=t;}}return {best,at,candidates:E.size}};
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
function census(r){
  const m=2**r, A=[0,2,2,4,3,4,2,2,0], B=[0,2,3,2,4,4,2,2,0];
  const ps=Array.from({length:12*m-2},(_,i)=>i+5).filter(prime);
  const forced=ps.filter(p=>height(p).best<=m);
  const b=forced.reduce((x,p)=>x*BigInt(p),1n);
  const valid=(M,p)=>{
    const s=Number(M%BigInt(p));
    if(!s)return true;
    const mark=new Set([s*9*m%p,(s*(9*m+1)+2)%p]);
    for(let j=0;j<m;j++) for(let i=0;i<9;i++) for(const a of [A[i],B[i]])
      mark.add((s*(9*j+i)+a)%p);
    return mark.size<p;
  };
  let k=1n;
  while(b*k<3n||ps.some(p=>!valid(b*k,p)))k++;
  return [forced,String(b*k)];
}
console.log([0,1,2,3].map(census));
```
