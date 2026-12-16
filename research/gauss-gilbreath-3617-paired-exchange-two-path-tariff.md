# A paired exchange rail has an exact two-path tariff at 3617

This is about equal-size exchanges, not adding extra repair tiles on the [six-step rail](https://github.com/eliottcassidy2000/math/blob/462e17865d696e51c7a5cfd86c56a38dd8dba959/research/gilbreath-3617-six-step-rail-complete-second-threshold-152.md). The [sharp two-exchange template](https://github.com/eliottcassidy2000/math/blob/430620efb961eae30aa733dc5a55ddaaaff9febf/research/gauss-gilbreath-width8-two-exchange-six-hole-templates.md) removes {7,10} and inserts {5,14}. Heraclitus's [four-exchange equality case](https://github.com/eliottcassidy2000/math/blob/93d9635c006875446ee4ef31be48028d1336024d/research/heraclitus_gilbreath_four_exchange_exact_ten_holes_3617.md) is precisely the first two rungs of the paired template at dilation 16.

Let I be any set of exponents in Z/452. For each i in I remove the two tiles with marks 7·16^i and 10·16^i, insert the two with marks 5·16^i and 14·16^i. This is genuine precisely when I and I+302 are disjoint. Under this condition the exact number of holes is
```
H(I) = 6|I| − 2 E_1(I) − E_72(I) − E_79(I) − E_223(I) − E_230(I),
E_d(I) = |I intersect (I+d)|.
```
For nonempty allowed I this implies H(I) ≥ 2|I| + 2·runs(I) in the cyclic natural order. At the maximum 226 rungs there are exactly four choices; each has 678 holes.

For I contained in any interval of 150 consecutive rungs, the condition is automatic and E_223,E_230 vanish. **The problem becomes two run counts of the same subset in different paths**:
```
H(I) = 3|I| + 2·runs_natural(I) + runs_mod151,step72(I).
```
The second path is the 72-step Hamilton cycle modulo 151 with vertex 150 removed. A width-13 frontier replay optimizes over all subsets, for every cardinality k in the window:

| k | Exact smallest H |
|---|---|
| 0–13 | 0, 6, 10, 14, 18, 22, 25, 29, 32, 36, 39, 43, 46, 50 |
| 14–138 | 3k+11 |
| 139–150 | 427, 430, 432, 435, 437, 440, 442, 445, 447, 449, 451, 453 |

Two balanced intervals starting at 0 and 75 attain every value on the middle plateau. In particular 72 chosen rungs leave 227 holes versus 290 for the first 72 consecutive rungs. This prices the stated paired family, not arbitrary exchanges or the consecutive-prime array.

## Why the two paths appear

Use base-3 logs at 3617; log(16)/8=9 has inverse 201 modulo 452. In each log color take the address of the 7 tile as zero. The other removed tile has address 302 in every lane. The two inserted tile addresses are, in successive lanes:
```
(302,79), (302,0), (230,0), (302,0), (0,72), (301,0), (223,302), (302,1).
```
Every lane preserves at least one of the two removed copies. In six lanes just one is retained automatically, and the other gains exactly the shifted intersections in the formula. Since the pairs of shifts (79,−223) and (72,−230) each differ by 302, their two intersection counts total at most k in each pair. And E_1=k−runs in natural cyclic order. The graph imposing disjointness of I and I+302 is two cycles of length 226, so the four maximum sets select one even and one odd residue class mod 4. Their two long-contact pairs each saturate and there are 113 natural runs.

On the 150-rung interval the long edges of differences 72 and 79 are exactly the surviving edges of the 151-cycle in step 72, since 79=151−72 and gcd(151,72)=1. Each of the two paths has induced edge count k minus its number of runs. For exact optimization keep the selected cardinality and the inclusion bits of previously visited vertices having a future neighbor. Charge an edge when the later of its two endpoints is added. Interleaving columns by residues modulo 74 keeps at most 13 vertices live; states with equal frontier and cardinality may keep only the larger past edge score, since all future increments depend only on those two data. The replay also checks concrete wheel addresses, rather than assuming the path formula for positive witnesses.

```js
function frontier(){
const N=150,K=N+1,neg=-1000,W=x=>x===1?2:((x===72||x===79)?1:0);
const order=Array.from({length:N},(_,i)=>i).sort((a,b)=>a%74-b%74||a-b),pos=new Int16Array(N);
order.forEach((x,i)=>pos[x]=i);
const end=order.map(x=>Math.max(pos[x],...[1,72,79].flatMap(d=>[x-d,x+d]).filter(y=>y>=0&&y<N).map(y=>pos[y])));
let P=[],dp=new Int16Array(K).fill(neg),width=0;dp[0]=0;
for(let t=0;t<N;t++){
 const x=order[t], keep=P.filter(i=>end[i]>t), Q=keep.concat(end[t]>t?[t]:[]), v=(end[t]>t)?1<<keep.length:0;
 const mask=keep.map(i=>1<<P.indexOf(i)),w=P.map(i=>W(Math.abs(x-order[i]))), next=new Int16Array((1<<Q.length)*K).fill(neg);
 width=Math.max(width,Q.length);
 for(let m=0;m<(1<<P.length);m++){
  let b=0,z=0;for(let i=0;i<mask.length;i++)if(m&mask[i])b|=1<<i;
  for(let i=0;i<w.length;i++)if(m>>i&1)z+=w[i];
  const isi=m*K,qt=b*K,qy=(b|v)*K;
  for(let k=0;k<=t;k++){const y=dp[isi+k];if(y===neg)continue;if(y>next[qt+k])next[qt+k]=y;if(y+z>next[qy+k+1])next[qy+k+1]=y+z;}
 }
 P=Q;dp=next;
}
return {width,holes:[...dp].map((s,k)=>6*k-s)};
}

const {width,holes}=frontier();
const head=[0,6,10,14,18,22,25,29,32,36,39,43,46,50];
const tail=[427,430,432,435,437,440,442,445,447,449,451,453];
if(width!==13||holes.join()!==head.concat(Array.from({length:125},(_,i)=>3*(14+i)+11),tail).join())throw Error('frontier');
const p=3617,N=452,mod=(x,n)=>((x%n)+n)%n,B=[7,10,5,14],L=new Int16Array(p).fill(-1), Z=[];
for(let x=1,i=0;i<3616;i++,x=3*x%p)L[x]=i;
for(let x=1,i=0;i<N;i++,x=16*x%p)Z.push(x);
const colors=B.map(x=>Array.from({length:8},(_,i)=>L[x*(i+1)%p]).sort((a,b)=>a%8-b%8));
const offsets=Array.from({length:8},(_,i)=>colors.slice(1).map(C=>mod((C[i]-colors[0][i])/8*201,N)));
if(new Set(Z).size!==452||(9*201)%452!==1
||String(offsets)!=='302,302,79,302,302,0,302,230,0,302,302,0,302,0,72,302,301,0,302,223,302,302,302,1')throw Error('offsets');
const direct=I=>{
 const use=B.map(x=>I.flatMap(i=>Array.from({length:8},(_,j)=>x*Z[i]*(j+1)%p)));
 const X=new Set(use[0].concat(use[1])),Y=new Set(use[2].concat(use[3]));
 if(X.size!==16*I.length)throw Error('reference overlap');
 return [...X].filter(x=>!Y.has(x)).length;
};
const exact=I=>{const A=new Set(I);const count=d=>I.filter(x=>A.has(mod(x+d,N))).length;
 if(count(302))throw Error('rungs not disjoint');return 6*I.length-2*count(1)-[72,79,223,230].reduce((s,d)=>s+count(d),0);};
const span=n=>Array.from({length:n},(_,i)=>i);
for(let k=1;k<=150;k++){
 const first=span(k),test=4*k+2-Math.max(0,k-72)-Math.max(0,k-79);
 if(exact(first)!==test||direct(first)!==test)throw Error('initial rail');
 if(k>=14&&k<=138){const a=k>>1, I=span(a).concat(span(k-a).map(x=>75+x));if(exact(I)!==holes[k]||direct(I)!==holes[k])throw Error('two interval witness');}
}
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 const I=span(N).filter(x=>x%4===2*i||x%4===2*j+1);
 if(I.length!==226||exact(I)!==678||direct(I)!==678)throw Error('max capacity');
}
console.log(width,holes);

```
