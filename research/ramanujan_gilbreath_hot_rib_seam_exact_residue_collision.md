# An exact residue test at the first hot-rib seam

The [growing hot-rib theorem](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md) produces high boundaries of actual consecutive-prime runs up until the two boundaries first meet. That comparison needs a new mark: the two exterior classes *together*. Here is an exact certificate for what the classes can guarantee, even when the fold signs are unknown.

Take odd squarefree m and write b for the interior prime class after division by 2 mod m. Suppose b is a unit and b+j is a nonunit for every 0<|j|≤H. A maximal run has exterior unit classes u,v, each different from b. Let A=U(m)∖{b}. The two ribs have residues up to sign b−u and v−b, because all interior half-gaps are multiples of m. At their first meeting the output is the absolute difference of the last heights. Its residue belongs, up to sign, to
```
v−u   or   u+v−2b.
```
Thus if both have least absolute residue >H, the first seam is also above H. The difference reads separation of the outer marks; the sum reads reflection across the inner mark. Neither alone suffices.

## Exact optimality as a residue-only test

Conversely suppose either residue admits an integer representative j∈[−H,H]. Choose signs ε_L,ε_R∈{±1} so that ε_L(b−u)−ε_R(v−b)≡j. Choose positive x,y with those signed residues and x−y=j; both can be as large as desired. Take a common interior half-gap C, a multiple of m larger than x,y, and use exterior half-gaps C+ε_L x and C+ε_R y. Their residues are the original required ones. On the first fold the exterior ribs become x and y, while the constant interior produces zeros; the ribs keep those values until meeting. Their seam is |j|. This works at any prescribed interior run length at least two primes (at least one interior gap), with every rib height above H. It is a formal half-gap construction, not an assertion that the chosen tape is realized by consecutive primes. In particular the residue test is necessary and sufficient for forcing a hot seam **from the marked classes alone**, not for predicting the true seam on a specified prime run.

## CRT count of the ambiguous exterior pairs

Let J={−H,…,H} modulo m, with its distinct representatives. For the marked isolated unit in question one necessarily has m>2H+1. Put
```
C(c)=prod_{p|m} (p−2+[p|c]).
```
Over the full units, C(c) counts the ordered pairs with difference c, and also those with sum c. Indeed at each prime one excludes zero and one other residue, which coincide exactly when p|c. After deleting b, isolation means a difference j∈J or sum 2b+j loses only the pair (b,b) at j=0. For each j,k∈J the intersection of the difference-j and sum-(2b+k) lines is the single pair (b+(k−j)/2,b+(k+j)/2) modulo m; count it only if both sites are in A. Thus the exact ambiguous count is
```
sum_{j∈J} C(j) + sum_{k∈J} C(2b+k) − 2
− sum_{j,k∈J} [ b+(k−j)/2∈A and b+(k+j)/2∈A ] .
```
If j,k have the same parity as signed integers, the two half-shifts are actually integers in [−H,H]; both sites then fail the A test. The subtractive term comes only from opposite parity. The bad fraction under independent uniform exterior classes is at most 2(2H+1)/(|U(m)|−1). This decays exponentially in H for the growing primorial-type mark, but it is a statement about the finite residue board. The distribution of true *first outside neighbors conditioned on a maximal prime run* is not supplied by Maynard’s same-class run theorem.

At m=15,a=7 mod 30,H=1 there are 23 ambiguous out of 49 ordered exterior pairs. An exact sieve through 2,000,000 gives 543 eligible maximal runs of length at least two, all brackets entirely below the cutoff: 290 certified hot seams, 99 additional hot seams in ambiguous classes, and 154 seams ≤1. Example of genuine cancellation: primes 4289 | 4297,4327 | 4337 give rib heights (4,5), then (11,10), then seam 1. Contrast 27361 | 27367,27397 | 27407 with certified seam 2. Here “seam” is the local cone where the ribs meet, not the leftmost prime-2 wall.

The [old Pythagorean light cone](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) motivates retaining a signed relative mark rather than comparing separate magnitudes. The [isolated unit phase](https://github.com/eliottcassidy2000/math/blob/0cf89a8c467cb316d9a51b5f9325802700cf0791/research/gilbreath_actual_prime_ribs_isolated_unit_phase_20261214.md) retains each rib independently; this note audits the first irreversible cross-comparison. One concrete next arithmetic test is to lower-bound the proportion of runs with exterior classes off both lines under the actual consecutive-neighbor conditioning. None of this forces an anchored spine to visit a bulk rib.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const mod=(a,m)=>(a%m+m)%m;
const near=(a,m)=>Math.min(mod(a,m),mod(-a,m));
function full(m,b,H){
 const ps=[];let x=m;for(let d=3;d*d<=x;d+=2)if(x%d===0){ps.push(d);while(x%d===0)x/=d;}if(x>1)ps.push(x);
 const U=Array.from({length:m},(_,i)=>i).filter(x=>gcd(x,m)===1&&x!==b);
 const good=x=>mod(x,m)!==b&&gcd(mod(x,m),m)===1;
 const prod=c=>ps.reduce((z,p)=>z*(p-(c%p?2:1)),1);
 let nD=0,nS=0,nBoth=0;
 for(let j=-H;j<=H;j++){
  nD+=prod(j)-Number(!j);
  nS+=prod(2*b+j)-Number(!j);
  for(let k=-H;k<=H;k++)nBoth+=Number(good((2*b+k-j)*((m+1)/2))&&good((2*b+k+j)*((m+1)/2)));
 }
 let actual=0;for(const u of U)for(const v of U)actual+=Number(near(v-u,m)<=H||near(u+v-2*b,m)<=H);
 if(actual!==nD+nS-nBoth)throw Error('CRT');
 return {nD,nS,nBoth,actual,total:U.length**2};
}
function walk(N,m,a,H){
 const composite=new Uint8Array(N+1),P=[];for(let i=2;i<=N;i++)if(!composite[i]){if(i>2)P.push(i);for(let j=i*i;j<=N;j+=i)composite[j]=1;}
 const Q=2*m,b=mod(a*((m+1)/2),m);let counts=[0,0,0,0],first={};
 for(let i=1;i<P.length-1;i++)if(P[i]%Q===a&&P[i-1]%Q!==a){let j=i+1;while(j<P.length&&P[j]%Q===a)j++;
  if(j===P.length)break;if(P[i-1]>Q&&j-i>=2){
   const u=mod(P[i-1]*((m+1)/2),m),v=mod(P[j]*((m+1)/2),m);
   const cert=near(v-u,m)>H&&near(u+v-2*b,m)>H;
   const arr=P.slice(i-1,j+1);let A=arr.slice(1).map((p,k)=>(p-arr[k])/2),ribs=[];
   while(A.length>1){const l=A[0],r=A.at(-1);if(l<=H||r<=H)throw Error('rib');ribs.push([l,r]);A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}
   if(cert&&A[0]<=H)throw Error('false cert');
   const stat=cert?0:A[0]<=H?1:2;counts[stat]++;counts[3]++;if(!first[stat])first[stat]={arr,ribs,seam:A[0]};
  }i=j-1;
 }return {counts,first};
}
const cases=[[15,7,1,23],[105,121,2,219],[1155,1171,3,2881],[1155,2099,4,3653]];
for(const [m,a,H,target] of cases)if(full(m,mod(a*((m+1)/2),m),H).actual!==target)throw Error("count");
if(walk(2000000,15,7,1).counts.join()!=="290,154,99,543")throw Error("sieve");
```
