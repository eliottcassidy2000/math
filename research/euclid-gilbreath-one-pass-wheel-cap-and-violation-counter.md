# One forward pass gives the exact indexed wheel cap cover

[Hardy's two-pass wheel test](https://github.com/eliottcassidy2000/math/blob/86a8a4d8c7afb58152ed8ffb4bb2e210eae6635d/research/hardy-gilbreath-indexed-wheel-prime-cap-two-pass-cover.md) is exact. When deciding only whether the edge passes the cap, one can avoid rebuilding its backward pass at every potential right anchor. Keep two **earliest** positions, one ordinary and one following a violation. This verifies the old counts and applies to the [shorter cap-two certificates](https://github.com/eliottcassidy2000/math/blob/641ba4e38b8158d249cc1e456fc9b1d08024d114/research/euclid-gilbreath-cap-two-leading-seam-wheel-certificate.md).

Use the half-coordinate h=(p−1)/2. Each unnamed position is filtered by its supplied parity (deduced from the left anchor and the ordered half-gap parity tape) and by the chosen small-prime wheel. Write N_j(x) for the least allowed coordinate at slot j strictly above x. Fix the indexed left endpoint. At a current slot E is the earliest coordinate among all allowed partial layouts, and D is the earliest among those with at least one half-gap exceeding its prescribed cap. Initialize E to the left anchor, D to infinity. At a new slot j with cap B on its incoming gap the exact update is
```
E' = N_j(E),
D' = N_j(min(D,E+B)).
```
An old violation can be followed by the earliest available step from D. A new violation can be obtained by taking an ordinary earliest prefix ending at E and then a jump strictly greater than B. Both are actual partial layouts, and monotonicity makes their earliest endpoints sufficient. Thus a proposed true right anchor h_j is consistent iff h_j≥E', and certifies the cap in the wheel relaxation iff h_j<D'. A right endpoint above the earliest witness can replace that witness, since increasing only the final coordinate cannot erase an existing violation. This is also why the edge test works when caps vary by slot.

By heredity for actual indexed anchors, farthest-feasible greedy minimizes the required jumps (use the prefix-dominance argument from the two-pass proof). The two earliest coordinates update once for each accepted candidate and once for a failed trial before each committed edge. This is O(N) successor calls for N slots over the entire cover, versus a new sweep over each candidate edge. Successors can be tabled on the finite coordinate interval; the replay simply walks through the wheel mask.

**Extension to exception patches.** Keep D_t for the earliest position reached after at least t cap violations. Initialize D_0=E and D_t=∞ for t>0. The exact simultaneous recurrence is
```
D'_0 = N_j(D_0),   D'_t = N_j(min(D_t,D_(t−1)+B)) (t≥1).
```
Thus if q exceptions are already measured, D_(q+1)>h_j certifies that the list is complete; alternatively disable the violation branch on the named patch slots to certify that every slot *outside* those patches meets cap. This gives an O(q) per-slot extension, separately from evaluating the actual exceptional cones. The same argument works with a general allowed-position mask, not just residues.

## Million-gap results

Extra indexed witnesses beyond each exact base, with the listed right anchors preverified:
```
wheel through        original 4009 head   10288-mark/3971 head   10454-mark/2732 head
no wheel                   100476                100134               100286
17                          60323                 60139                60186
31                          46718                 46561                46580
47                          37368                 37235                37240
97                          22413                 22321                22323
```
At wheel 97 the compact schedule's exact segment jump counts before free anchors are 42,135,254,653,1803,5107,14334. Reproduced Hardy's wheel-17 longest jump 1,748,797→1,749,569. At wheel 97 the compact schedule includes a 9,530-integer jump 37,529→47,059 with 883 ranked slots at cap 36; the rival layout with a violating gap needs an endpoint at least 12 half-coordinate units farther right. A larger wheel costs extra arithmetic filtering; these numbers do not price that computation or verify the supplied ranks, parity, or height observations. The result is finite, not a uniform bound.

## Replay

```js

const N=1048576,M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const h=Int32Array.from(p,x=>(x-1)/2),H=h[N],inf=1<<29,sieve=new Uint8Array(H+1);
const old=[4009,7884,15395,30747,61514,125575,256613,518330,N], OC=[36,43,43,57,66,74,77,77];
const compact=[3971,12470,26290,54754,115582,243094,504518,N], CC=[36,43,57,66,74,77,77];
const short=[2732,5741,12470,26290,54754,115582,243094,504518,N], SC=[36,36,43,57,66,74,77,77];
function nxt(v,parity){if(v>=H)return inf;v++;if((v&1)!==parity)v++;while(v<=H&&sieve[v])v+=2;return v<=H?v:inf;}
function cover(split,cap){
 const counts=[];let longest=null;
 for(let q=0;q<cap.length;q++){
  const C=cap[q],stop=split[q+1];let i=split[q],jumps=0;
  while(i<stop){
   let j=i,E=h[i],D=inf;
   while(j<stop){
     const j1=j+1,t=h[j1]&1;
     const dd=Math.min(nxt(D,t),nxt(E+C,t)),ee=nxt(E,t);
     if(ee>h[j1])throw Error("data");
     if(dd<=h[j1])break;
     E=ee;D=dd;j=j1;
   }
   if(j===i)throw Error("cap");
   const len=p[j]-p[i];
   if(!longest||len>longest[0])longest=[len,p[i],p[j],j-i,C,D===inf?null:D-h[j]];
   i=j;jumps++;
  }
  counts.push(jumps);
 }
 const total=counts.reduce((x,y)=>x+y);
 return {counts,total,extra:total-cap.length,longest};
}
for(const q of [1,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 if(q>1)for(let j=(q-1)/2;j<=H;j+=q)sieve[j]=1;
 if([1,3,5,7,17,31,47,97].includes(q))console.log([q,cover(old,OC),cover(compact,CC),cover(short,SC)]);
}

```
