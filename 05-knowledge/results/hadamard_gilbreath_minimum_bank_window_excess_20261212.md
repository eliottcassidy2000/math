# Decode the excess windows of a minimum full burst bank

The [long-burst theorem](https://github.com/eliottcassidy2000/math/commit/108227bc2ad1cc9e51a78f725c07103cb98db173) reduces optimal fixed banks for m>=2 to k full segments on a B-cycle. Here s=B-r is the live window length, d is the required distance, and k=ceil(Bd/s). This note counts labeled optimal banks without scanning the 2^B choices. No assertion about actual prime starts is involved.

Write
```
w_i = b_i + ... + b_(i+s-1),    e_i = w_i-d,    E = sk-Bd.
g = gcd(B,s),                   N = B/g.
```
An optimal bank b has precisely k ones and all e_i>=0. Now 0<=E<s. The correct coordinates for reconstruction are the g strand cycles of adding s:
```
b_(i+s)-b_i = e_(i+1)-e_i.
```
Summing on each strand shows that every residue class mod g has the same excess mass E/g. Conversely, enumerate only nonnegative excess vectors obeying these g mass constraints. On each strand take the cumulative sums of the displayed differences, starting at zero. If the range is bigger than one, reject. If it is one, the strand has exactly one binary lift, by subtracting the minimum. If it is zero, the strand may be uniformly zero or uniformly one. Write k0 for the number of forced ones and z for the number of constant strands. The exact contribution of the excess vector is
```
binom(z,(k-k0)/N),
```
interpreted as zero outside its integer domain. Indeed, fixing total k forces the reconstructed window sums to be exactly d+e_i: their successive differences agree, and their averages fix the integration constant. This enumerates binom(N+E/g-1,E/g)^g excess candidates, with O(B) reconstruction work each, rather than enumerating all banks. It is useful when the rounding excess E is small, regardless of the distance d.

## Coprime case: a dual spacing dictionary

For g=1 and E>0 write a for the inverse of s mod B, chosen in 1..B-1. One unit of excess at position j has a binary primitive: start a length-a interval at j-1+s in stride-s order and end it at j. This solves the difference equation, because it rises once at j-1 and falls once at j. For E units, sum the E such intervals with multiplicity. Let h=(aE-k)/B. Subtract h at every site. This is the only possible lift of weight k, and it is binary exactly when the interval multiplicities lie in {h,h+1}.

Order the E marked interval starts cyclically in stride-s coordinates and record their E gaps, allowing zero gaps for repeated starts. Their sum is B. The multiplicity condition reads:
* Every h consecutive gaps sum to at most a (vacuous if h=0).
* Every h+1 consecutive gaps sum to at least a.

In fact every a-cell window must contain h or h+1 starts. The distance between the first and the (h+2)-nd start must be >=a, and after each start the next h starts fit within a cells. The number of labeled banks is B/E times the number of ordered gap vectors obeying the two inequalities. To see the normalization even with repeated starts, cyclically mark one of the E occurrences, then record its absolute address and scan the gaps. Occurrences at a repeated address are ordered by their position in the run of zero gaps, so this counts each bank E times.

Thus a dense optimal bank becomes a sparse marked configuration. The modular inverse changes the interval geometry, and the only remaining test is two local spacing bounds on the marks.

## Closed low-excess counts

* E=0: the exact count is binom(g,k/N), since all strands are constant. In particular, the 34-site, distance-3 eight-hub case has B=8, s=6, k=4, g=2 and exactly two alternating banks.
* E=1: necessarily g=1. Each of the B excess positions produces one admissible length-a interval, so the count is B.
* E=2, g=1: put l=min(a,B-a). If 2a<B the two length-a intervals must be disjoint; if 2a>B their complements must be disjoint. There are B(B-2l+1)/2 banks. A repeated mark gives neither a valid disjoint pair nor a covering pair.
* E=2, g=2: put a=(s/2)^(-1) modulo N. There is one mark per strand. If the marks are at ordinary coordinates 2u and 2v+1, the binary primitive lengths are ell=(u-v)a mod N and (a-ell) mod N. A zero-length strand may instead be filled, adding N. For each ell there are N choices of the pair of addresses. For k=a, ell ranges from 0 through a: the count is N(a+1). For k=a+N take ell>a or the two endpoints with a filled constant strand: the count is N(N+1-a).
* No other g is possible at E=2 since g divides E.

## Replay

351 parameter sets with B<=14 and E<=4 checked against literal full banks, including 224 independent coprime gap replays.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function choose(n,k){if(k<0||k>n||k%1)return 0;let s=1;for(let i=1;i<=k;i++)s=s*(n-i+1)/i;return s;}
function reconstruct(B,s,K,d){
 const g=gcd(B,s), N=B/g, E=s*K-B*d, e=Array(B).fill(0);let total=0;
 function read(){
   let k0=0,z=0;
   for(let r=0;r<g;r++){
     let v=0,min=0,max=0,sum=0,i=r;
     for(let t=0;t<N;t++){sum+=v;v+=e[(i+1)%B]-e[i];min=Math.min(min,v);max=Math.max(max,v);i=(i+s)%B;}
     if(v||max-min>1)return;
     if(max===min)z++;else k0+=sum-N*min;
   }
   total+=choose(z,(K-k0)/N);
 }
 function fill(r,t,left){
   if(t===N){if(r+1===g)read();else fill(r+1,0,E/g);return;}
   for(let j=t===N-1?left:0;j<=left;j++){e[r+g*t]=j;fill(r,t+1,left-j);}
 }
 fill(0,0,E/g);return total;
}
function gapCount(B,s,K,E){
 let a=1;while(a*s%B!==1)a++;
 const h=(a*E-K)/B,gaps=Array(E);let hits=0;
 if(E===0)return 1;
 function gen(j,left){
   if(j===E){
     for(let i=0;i<E;i++){
       let c=0;for(let t=0;t<h;t++)c+=gaps[(i+t)%E];
       if(c>a||c+gaps[(i+h)%E]<a)return;
     }
     hits++;return;
   }
   for(let d=j===E-1?left:0;d<=left;d++){gaps[j]=d;gen(j+1,left-d);}
 }
 gen(0,B);return B*hits/E;
}
let trials=0,dual=0;
for(let B=2;B<=14;B++)for(let s=1;s<B;s++)for(let d=1;d<=s;d++){
 const K=Math.ceil(B*d/s), E=s*K-B*d;
 if(E>4)continue;
 let actual=0;for(let mask=0;mask<(1<<B);mask++){
   const b=Array.from({length:B},(_,i)=>(mask>>i)&1);
   if(b.reduce((a,b)=>a+b,0)!==K)continue;
   if(b.every((_,i)=>{let c=0;for(let j=0;j<s;j++)c+=b[(i+j)%B];return c>=d;}))actual++;
 }
 if(reconstruct(B,s,K,d)!==actual)throw Error([B,s,d,actual]);
 trials++;
 const g=gcd(B,s);if(g===1){if(gapCount(B,s,K,E)!==actual)throw Error(['dual',B,s,d,actual]);dual++;}
 if(E===2){
   let N=B/g,a=1;while(a*(s/g)%N!==1)a++;
   const l=Math.min(a,N-a);
   const want=g===1?B*(B-2*l+1)/2:N*(K===a?a+1:N+1-a);
   if(actual!==want)throw Error(['closed',B,s,d,actual,want]);
 }
}
console.log({trials,dual});
```
