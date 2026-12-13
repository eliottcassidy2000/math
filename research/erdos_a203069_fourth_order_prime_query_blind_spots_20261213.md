# A203069: fourth-order corrections for hidden primes and unqueried sums

This extends the [third-order query transcript expansion](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md) by one order. The [A203069](https://oeis.org/A203069) walk starts at 1 and at each step takes the least unused opposite-parity integer whose sum with the preceding term is composite.

Let H(Y) count unqueried odd primes at most Y, and U(Y) count all unqueried odds in [3,Y]. For a tuple of positive even gaps write N_(a,b,...) for the number of prime patterns p,p+a,p+a+b,... with 3 <= p <= Y, allowing intervening primes. Then the following identities hold with error O(Y/log^5 Y) in each line:
```
H = N_(6) - N_(2,4) - N_(4,2) - N_(6,6)
    + N_(4,2,6) + N_(6,2,4) + N_(6,4,2) + N_(6,6,6)
    + O(Y/log^5 Y).

U = π(Y) - N_(4) - N_(6) + N_(4,2) + N_(6,4) + N_(6,6)
    - N_(2,4,6) - N_(2,4,8) - N_(4,2,6)
    - N_(6,4,2) - N_(6,6,4) - N_(6,6,6)
    + O(Y/log^5 Y).
```
These are expansions in actual tuple counts, not Hardy–Littlewood asymptotics. All surviving fourth-order corrections increase H or decrease U (or both). For instance the pattern (6,2,4) corrects only H: it changes which untested odd sums are prime without increasing the net number of untested odd sums over its lower-order expansion.

## Local enumeration and the sieve remainder

Link successive odd primes when their gap is at most 128. By the [width-eight certificate and reset](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md), distinct clusters can be counted from synchronized natural frontiers. In detail, at step n every query is in [2n−17,2n+15]. Eight consecutive prime-free windows bring the used set back to its natural initial interval, and one further prime-free step puts the previous output back in natural position. A gap of 128 leaves more than enough steps for this reset and natural playback before the next cluster. Once synchronized, before the natural sum reaches the first blocker, no higher candidate is queried. Equally, once the next natural frontier is reached with all old blocker sums below it, the walk with those old blockers alone stays natural. Use O(1) endpoint allowances before the certificate starts or at Y; a large cluster near an endpoint can instead be charged to the sieve error below.

On a cluster of at most four blockers compute F(A)=(H,U) in isolation, comparing with the natural transcript in which no odd sums in that window are skipped. Shift the position of the first blocked natural sum to 0, so the previous output is −1; the consecutive odd sums are indexed by k=(previous+candidate+1)/2. The gaps fed to the program are halved. The replay stops 31 steps after the last blocked natural sum and certifies that the entire used set is natural again, the last output is natural, and no higher sum has yet been seen. At a physical gap >128 this gives disjoint local computations; the code also checks that triple coefficients with such a gap vanish when they occur as subsets of four linked blockers. When two actual clusters are crossed by one candidate tuple, its consecutive gap is >128, so it is not present in the formula.

The coefficient of a nonempty subset S is its Möbius difference Δ(S)=sum over T⊆S of (−1)^(|S|−|T|) F(T); equivalently subtract every proper nonempty subset coefficient from F(S). Singleton coefficients are (0,1), pair coefficients are (0,−1) at gap four and (1,−1) at gap six, and there are six nonzero triple coefficients before admissibility filtering as in the preceding note. Direct enumeration of every linked four-set (64^3 gap triples) yields 17 nonzero differences. Ten exhaust all residues modulo 3 and can contribute only for finitely many primes p. The seven remaining rows also pass every larger prime modulus (a set of four cannot exhaust five residue classes). This yields the displayed fourth-order terms by collecting the subset coefficients cluster by cluster.

Every prime in a cluster of size at least five belongs to some five successive members of diameter at most 512. There are finitely many such offset patterns. For each, the fixed-tuple [Selberg upper bound, Green–Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5) gives O(Y/log^5 Y) occurrences; an inadmissible pattern has only finitely many. A cluster of size m affects an interval of length O(m) in the sum coordinate (its gaps are bounded and reset costs only a fixed collar). Each such prime also participates in only O(1) of the fixed tuples in the formulas. Thus discarding these clusters and retaining just the displayed pattern counts changes each side by O(Y/log^5 Y). No lower bound for prime tuples is used.

## Exact replay (JavaScript)

```js

function prof(A){
  const last=A.at(-1)??0, end=last+31;
  const blocked=new Uint8Array(end+32), used=new Uint8Array(end+32), seen=new Uint8Array(end+32);
  for(const a of A) blocked[a]=1;
  let prev=-1,min=[0,1], maxSeen=-1;
  for(let i=0;i<=end;i++){
    for(let y=min[i&1];;y+=2)if(!used[y]){
      const k=(prev+y+1)/2;
      if(!Number.isInteger(k)||k>=end+32)throw Error("index");
      seen[k]=1;maxSeen=Math.max(maxSeen,k);
      if(!blocked[k]){
        prev=y;used[y]=1;
        while(used[min[i&1]])min[i&1]+=2;
        break;
      }
    }
  }
  if(prev!==end||min[(end+1)&1]!==end+1||min[end&1]!==end+2||maxSeen!==end)throw Error("reset");
  let h=0,u=0;for(const a of A)h+=1-seen[a];
  for(let k=0;k<=end;k++)u+=1-seen[k];
  return [h,u];
}
function run(){
 const p=[],t=new Map(), rows=[], raw=[];
 for(let a=1;a<=192;a++)p[a]=prof([0,a]);
 for(let a=1;a<192;a++)for(let b=1;a+b<=192;b++){
   const r=prof([0,a,a+b]),z=[r[0]-p[a][0]-p[b][0]-p[a+b][0],r[1]-p[a][1]-p[b][1]-p[a+b][1]+3];
   if(z[0]||z[1])t.set(193*a+b,z);
   if((a>64||b>64)&&(z[0]||z[1]))throw Error("long triple");
 }
 for(let a=1;a<=64;a++)for(let b=1;b<=64;b++)for(let c=1;c<=64;c++){
   const pts=[0,a,a+b,a+b+c];
   const r=prof(pts);r[1]-=4;
   for(let j=1;j<4;j++)for(let i=0;i<j;i++){const [h,u]=p[pts[j]-pts[i]];r[0]-=h;r[1]-=u-2;}
   for(let k=2;k<4;k++)for(let j=1;j<k;j++)for(let i=0;i<j;i++){const [h,u]=t.get(193*(pts[j]-pts[i])+pts[k]-pts[j])??[0,0];r[0]-=h;r[1]-=u;}
   if(r[0]||r[1]){
     const row=[2*a,2*b,2*c,...r];raw.push(row);
     if(new Set(pts.map(x=>x%3)).size<3)rows.push(row);
   }
 }
 return {rows,raw};
}

const result=run();
const expected={"rows":[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],[6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]],"raw":[[2,2,2,1,0],[2,2,6,-1,1],[2,2,10,1,-1],[2,4,4,-1,1],[2,4,6,0,-1],[2,4,8,0,-1],[2,4,10,1,-1],[2,8,4,0,1],[2,8,6,-1,1],[4,2,6,1,-1],[4,4,2,0,-1],[6,2,2,0,-1],[6,2,4,1,0],[6,2,8,-1,1],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]]};
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
console.log(result.rows);

```
