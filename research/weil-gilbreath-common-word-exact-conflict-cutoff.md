# Exact common-word cutoff for all single-prime hub phases

The [near-capacity gluing theorem](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) guarantees one physical word valid from all individually permissible phases at depth L−s when p≥10010(s+3). Here is the exact cutoff for any p>10010, including sharp cases. Put M=10010 and let L be the one-prime capacity. The improved uniform guarantee is

```
0 ≤ s < floor(p/M).
```

It is sharp throughout the prime class p≡417 mod M: the first failure is exactly s=floor(p/M). For example p=10427 has capacity 322, and one word works at 322 but cannot serve all phases at 321. At p=31259 the guarantee is much stronger than the uniform bound: one word works at every depth **631–1311**, and fails at 630.

## Maximum conflict length

Use the divided cap-291 offsets and five block masks from the linked theorem. In macro-index order an optional offset x has a nearest mandatory boundary on each side, since the consecutive mandatory indices 0,p−1 close the seam. Write l_x and r_x for the number of clean slots strictly between its hit and those two boundaries. For a length-m permissible window, its hit can occupy word slot j exactly when
```
0≤j<m,  j≤l_x,  m−1−j≤r_x.
```
Different optional offsets imposing a constraint at the same slot correspond to different permissible phases. The same word works for every phase iff all masks simultaneously imposed at each (slot,block) have nonempty intersection. Independent choices of physical blocks then assemble a word.

A minimal incompatible set S of marks lies in one block. Its masks have empty intersection, and because a block has at most three choices, at most three marks are needed (choose one mask excluding each choice). Thus enumerate incompatible pairs and pairwise-compatible incompatible triples. For such S its marks can coincide at one slot across permissible phases at exactly lengths
```
1 ≤ m ≤ B_S := 1 + min_{x∈S} l_x + min_{x∈S} r_x.
```
Both inequalities in the alignment test can be met at once precisely up to that length. Therefore the exact forbidden-depth set is 1 through B=max_S B_S, and the exact common-word interval is B+1 through L. No pairwise approximation and no fixed phase choice is involved.

For instance at p=17989, incompatible pairs cease at length 509 but a triple persists to **527**, even though every two phases at depth 527 do share a word. The three masks in one ternary block are 110, 101 and 011, at optional offsets 3670, 3603 and 3393. Their three separate exclusions align at a physical slot and erase all three choices. This is the [physical three-window obstruction](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md) mechanism on one prime across differing phases, rather than on different overlapping guarded windows. The [marked shell test](https://github.com/eliottcassidy2000/math/blob/4435d7996f5d9281f1804d97b98677081bd34725/research/rainbow-six-symbol-marked-shell-factorization-and-triple-obstruction.md) supplies another exact instance of pairwise data not seeing a triple. The [atlas’s tied-gap threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/fed58a75b893e97412923b241cfba7f9978ac613/abstract-concepts/gilbreath-hub-two-letter-tied-gap-cutoffs.md) instead asks for at least one phase and varies the two-letter period; these are distinct quantifiers.

## Sharp uniform bound

In a fixed unit class write p=r+tM, 0<r<M. All labeled hit indices are (kp−o)/M. For any marked distance, its integer length is the floor or ceiling of its projected slope times p/M, since the signed physical offset difference has magnitude less than M. Thus at p>M a larger slope cannot have a strictly smaller distance than a smaller slope. Equal slopes increase by the same amount when p increases by M.

Consequently L increases by the largest mandatory gap slope D each step in t. For S the exact B_S increases by b_S, the sum of its least left and least right projected slopes. Compute d=D−max_S b_S from the projected k-list, and compute L−B at the first modulus M+r (not necessarily prime; the formulas only require its coprimality to M). Both differences are ≥1 in all 2,880 classes, as the replay verifies. Hence L−B≥t. At a=4993, r=417, the incompatible marks 3383 and 3800 achieve B at t=1 and their B_S increases by 309 while L increases by 310. Thus L−B=t in that class. The replay also shows the projected *pair* threshold is strictly too small in 46 classes. These are single-prime physical-word results, not a shared solution to simultaneous primes or an actual prime progression.

## Replay

Use `M,O,R` from the JS replay in the near-capacity note, then append the following. The `p=0` flag uses projected coordinates, not modulus zero; both thresholds then subtract one, so their difference is D−max b_S.

```js

function evaluate(a,p){
 const P=O.map(o=>[o===M?M:a*o%M,o]).sort((a,b)=>a[0]-b[0]);
 const at=(k,o)=>p===0?k:(k*p-o)/M;
 const Q=P.map(x=>at(...x)), T=Array.from({length:5},()=>[]);
 for(const [o,b,z] of R){
  const k=a*o%M,f=at(k,o);let i=1;while(P[i][0]<k)i++;
  T[b].push({o,b,z,l:f-Q[i-1]-1,r:Q[i]-f-1});
 }
 let bad=0,w=null,pair=0;
 function score(xs){let v=1+Math.min(...xs.map(x=>x.l))+Math.min(...xs.map(x=>x.r));if(xs.length===2)pair=Math.max(pair,v);if(v>bad){bad=v;w=xs;}}
 for(const A of T)for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  let x=A[i],y=A[j];if(!(x.z&y.z))score([x,y]);
  else for(let k=j+1;k<A.length;k++){let z=A[k];if((x.z&z.z)&&(y.z&z.z)&&!(x.z&y.z&z.z))score([x,y,z]);}
 }
 let c=Math.max(...Q.slice(1).map((x,i)=>x-Q[i]-1));return {a,p,c,bad,pair,w,delta:c-bad};
}

const worst=[], trip=[];
for(let a=1;a<M;a++){
 let x=a,y=M;while(y)[x,y]=[y,x%y];
 if(x!==1)continue;
 let r=1;while(a*r%M!==1)r++;
 let slope=evaluate(a,0), first=evaluate(a,M+r);
 if(slope.delta<1||first.delta<1)throw Error("uniform cutoff");
 if(slope.delta===1)worst.push(a);
 if(slope.bad>slope.pair)trip.push(a);
}
if(worst.join()!=="3167,3579,4993,5017,6431,6843"||trip.length!==46)throw Error("class census");
function prime(p){for(let k=2;k*k<=p;k++)if(!(p%k))return false;return true;}
for(const [a,p,L,B,P] of [[4993,10427,322,321,321],[8829,31259,1311,630,630],[69,17989,766,527,509]]){
 const j=evaluate(a,p);
 if(!prime(p)||a*p%M!==1||[j.c,j.bad,j.pair].join()!==[L,B,P].join())throw Error("example");
}
const lo=evaluate(4993,10427),hi=evaluate(4993,20437);
if(hi.c-lo.c!==310||hi.bad-lo.bad!==309||
  ![lo,hi].every(q=>q.w.map(x=>x.o).join()==="3383,3800"))throw Error("sharp class");
```
