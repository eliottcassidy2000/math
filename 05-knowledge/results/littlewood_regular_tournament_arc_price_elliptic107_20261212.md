# Regular tournaments interpolate between arbitrary and Cayley arc prices

[Euclid's elliptic 107 comparison](https://github.com/eliottcassidy2000/math/commit/97eab0406bb9f7efd617fe2fdf6fd2dd3aebe9ae) has a sharp third price. On 729 geometric 27-torsion points, requiring a *regular* tournament gives 703 disagreeing arcs for ordinary Frobenius and 27 for its marked translate. The respective unrestricted prices are 351 and 13; the Cayley price is 9,477 in both cases.

## A general lower bound

Let g be a permutation on odd N points and k its number of even vertex cycles. Compare a tournament T with the orientation obtained by transporting T through g. The unordered pairs which return with their endpoints switched are exactly the antipodal pair orbits, one per even vertex cycle. Each such orbit has an odd number of disagreements and every other orbit an even number. All disagreeing antipodal pairs form a matching, of size a>=k. If T is regular, the two tournaments have identical outdegrees vertexwise. Thus the disagreement edges oriented as in T are balanced at every vertex. Each of the 2a matched endpoints needs another discrepancy edge, so total disagreements are at least 2a. Parity forces the bound 2k+(k mod 2).

## Cases of equality

The bound is attained for any involution on odd N. It is also attained when there are k rotating cycles of common even length L, plus one rotating odd cycle of length M dividing L/2. Treat the leftover odd vertices in the involution case as M fixed vertices (L=2). Put L=2h and M=2s+1. In every even cycle orient the short forward differences 1,...,h-1 forward. Orient antipodal pairs from the first half to the second, except in the second cycle of each matched pair, where they point backward. Each even cycle contributes exactly one disagreement of this kind.

Pair off the even cycles, leaving at most one unpaired cycle. Within a matched pair A,B, orient A_i -> B_j at modular differences 1,...,h-1, and at difference zero only for i in the second half. Thus degrees restricted to A and B together are L-1 at every A vertex and L at every B vertex. There are two cross disagreements, at the two transitions of the difference-zero sequence. Between even cycles in different groups, use any h difference classes from one cycle to the other, adding h wins per vertex without discrepancies.

In the odd rotating block use the regular cyclic tournament. For each pair A,B orient A toward M-block positions in s+1 classes of j-i mod M and B toward the complementary classes. Since M divides L, each odd vertex wins exactly L arcs against a pair and the even vertices get respectively s+1 or s wins. These arcs contribute no disagreements. If one even cycle remains, orient its edges toward the M-block at differences 1,...,s, and at difference zero only from its second half. Each odd vertex then wins h arcs against this cycle, because each half of length h projects evenly onto M. Each even vertex gets s or s+1 wins to cancel its antipodal imbalance. The separation has just two cross disagreements, along the difference-zero orbit.

For an involution, each matched pair uses the same orientation to the fixed block, reading classes as actual fixed labels j instead of j-i. For an unpaired transposition, use the directed triangle through fixed label 0, with the second transposition vertex beating 0 and the first losing to 0. Fixed labels 1,...,s beat both transposition vertices; labels s+1,...,2s lose to both. In the regular cyclic orientation of the fixed labels, reverse the s arcs i -> s+i for 1<=i<=s. This gives the former group internal outdegree s-1 and the latter s+1, exactly compensating for their 2 or 0 wins against the pair. Only the two edges to label 0 disagree. Thus in either construction there are k antipodal discrepancies and 2*ceil(k/2) further discrepancies, meeting the bound.

Ordinary Frobenius here is an involution with k=351. Its marked translate has k=13, L=54 and M=27. The cycle data and Cayley counts are those of Euclid's note; the regular lower bound and attaining orientations above do not require a Collatz orbit interpretation.

## Replay

The code checks both the regular degree and every disagreement edge, including 220 small tests and the two 729-vertex cases.

```js
function test(L,k,M,rotateOdd){
 const N=L*k+M,A=Array.from({length:N},()=>new Uint8Array(N));
 const set=(v,w,b)=>{A[v][w]=+b;A[w][v]=+!b;}, mid=L/2,s=(M-1)/2;
 for(let a=0;a<k;a++)for(let i=0;i<L;i++)for(let j=i+1;j<L;j++){
   const d=j-i;set(a*L+i,a*L+j,d<mid||d===mid&&a%2===0);
 }
 for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)for(let i=0;i<L;i++)for(let j=0;j<L;j++){
   const d=(j-i+L)%L, paired=a%2===0&&b===a+1;
   set(a*L+i,b*L+j,paired?d>0&&d<mid||d===0&&i>=mid:d<mid);
 }
 for(let i=0;i<M;i++)for(let j=i+1;j<M;j++)set(k*L+i,k*L+j,j-i<=s);
 if(!rotateOdd&&k%2)for(let i=1;i<=s;i++)set(k*L+i,k*L+s+i,false);
 for(let a=0;a<k;a++)for(let i=0;i<L;i++)for(let j=0;j<M;j++){
   const leftover=k%2&&a===k-1;
   const d=(j-i%M+M)%M;
   const win=leftover
      ?rotateOdd?d>0&&d<=s||d===0&&i>=mid:j===0?i===1:j>s
      :rotateOdd?(a%2===1?d<s:d>=s):(a%2===1?j<s:j>=s);
   set(a*L+i,k*L+j,win);
 }
 const g=v=>v<k*L?v-v%L+(v+1)%L:rotateOdd?k*L+(v-k*L+1)%M:v;
 if(A.some(r=>r.reduce((s,x)=>s+x,0)!==(N-1)/2))throw Error("not regular "+JSON.stringify({L,k,M,rotateOdd}));
 let defects=0;
 for(let v=0;v<N;v++)for(let w=v+1;w<N;w++)defects+=A[v][w]!==A[g(v)][g(w)];
 if(defects!==2*k+(k%2))throw Error("wrong cost "+defects);
 return {N,L,k,M,defects};
}
for(let k=0;k<=9;k++)for(let f=1;f<=11;f+=2)test(2,k,f,false);
for(const m of [1,3,5,7])for(let k=0;k<=9;k++)for(let r=1;r<=4;r++)test(2*m*r,k,m,true);
console.log(test(2,351,27,false),test(54,13,27,true));
```
