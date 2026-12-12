# A norm-circle triangle saves one probe at twenty labels

For the fixed binary sibling factor-vote model with two bad reports, the exact budgets at **20, 24, 26, 28, 30** core labels are **30, 35, 37, 39, 41** probes. This extends [the table through eighteen](https://github.com/eliottcassidy2000/math/commit/c2f52cd5cc6c1797243875e28cb775153c4ce0cb). At 22 labels the construction here leaves *32 or 33*, rather than quietly assuming that an ordinary distance-five bank has the required all-ones word.

## A balanced bank is a marked zero-sum Sidon set

Use [the coding dictionary](https://github.com/eliottcassidy2000/math/commit/487f633e9edcfea84cea507de63f81e840c6ee1b). If C is the list of parity-check columns then distance at least five says that {0}∪C is Sidon: all unordered pairs have distinct sum. The all-ones condition is exactly sum C=0. Conversely, take a Sidon set S of size r+1, translate it by a marked member a, and discard the translated zero. The new check sum is sum S + ((r+1) mod 2)a. Thus:
- If r is even, the mark must be the sum of S and must actually lie in S.
- If r is odd, the sum of S must be zero and any mark works.

These facts let us preserve the actual code condition rather than just its length. The binary Sidon correspondence and the maxima 24 in dimension 9 and 34 in dimension 10 appear in [Czerwinski and Pott’s theorem and table](https://www.aimsciences.org/article/doi/10.3934/amc.2023054). Therefore no bank of 29 probes can serve 20 labels, and no bank of n+10 probes can serve n≥24 labels. Shorter lengths are excluded as well, since repeating any coordinate of a code preserves dimension, distance, and the all-ones word. In particular the n+11 banks below are sharp.

## Triangle shortening over a norm-one circle

Take q=2^m and the norm-one circle U in F_(q²), the multiplicative group x^(q+1)=1. It is Sidon in the binary additive space: if a+b=s≠0 with a,b in U, then a^q+b^q=s^q=(a+b)/(ab), so their product is forced by their sum. The two elements are determined as an unordered pair by their quadratic equation. Also sum U=0.

When m is odd, this circle contains a primitive cube root ω. Each of the (q+1)/3 cosets of {1,ω,ω²} is an additive zero-sum triangle. Delete two members of one triangle. The surviving circle has size q−1, and its sum is exactly the third member. Mark that member and translate it to zero, giving a balanced bank of length q−2 with at most 2m checks. At m=5, the rank is exactly ten and the dimension is twenty: this achieves 30 probes. There are q+1 choices of the pair and mark, all related by multiplication on the circle. When m is even, no two-deletion shortening of this particular circle has the required mark: the sum of two deleted members a,b lies back on U only if a/b has order three, as follows from ((a+b)^(q+1)=1). This is not an obstruction for other Sidon constructions.

## Two layers: balancing a nonzero sum

For q=32 retain the 32-element set U minus {1} in the lower layer of F₂ × F₁₀₂₄. It has sum 1. In the upper layer choose an even-sized set V with sum 1 and no repeated pair sums, whose pair-sum set is disjoint from that of the lower bank. The two-layer union is then Sidon: a putative zero-sum four-set must have zero, two, or four upper points, and the two-plus-two case is exactly the forbidden pair-sum overlap. The union has even size and sum zero. Mark any lower member, translate and remove zero. Choosing V of sizes 4, 6, 8, 10 gives length 35, 37, 39, 41, with rank 11 respectively. The explicit V sets and exact checks are in the replay.

For 22 labels, dimension nine excludes length 31, and the 33-column balanced check bank obtained from [Chen's stored code](https://www.codetables.de/BKLC/BKLC.php?q=2&n=30&k=20) can be restricted to a 22-dimensional subcode containing the all-ones word. Hence the bracket 32–33. Whether a marked zero-sum 33-point Sidon set exists in dimension ten is not settled here.

## Three archive connections

- [Nim norm-circle insertion costs](https://github.com/eliottcassidy2000/math/commit/a63a0e04e03a59c288f1307ddb062de7d68e7f83) suggested separating the geometric allowed sites from the parity condition of a probe bank. Here the triangle is a deletion certificate, not a Nim move.
- [The distance-Cayley comparison with lonely runner](https://github.com/eliottcassidy2000/math/commit/b90753aff689c5dd1924eaf06eb0f4de9f7c0438) suggested treating allowed pair differences as an explicit connection set. It yields the two-layer Sidon criterion here, not a runner bound.
- [Dyadic phase trades in Gilbreath](https://github.com/eliottcassidy2000/math/commit/d2e06f765bda23179c813f21bb5ffa4423c87be0) suggested keeping the mark through shortening. The same unmarked number of deletions can produce a different check sum.

## Replay (Node.js)

The field uses the first irreducible binary polynomial of degree ten under bitmask order. Integer bitmasks describe the field elements. The replay checks pair-sum uniqueness including zero, the parity-check column sum, and the rank of every claimed optimum.

```js
function mod(a,b){while(a){const d=Math.clz32(b)-Math.clz32(a);if(d<0)break;a^=b<<d;}return a;}
function gf(m){
 let f;for(f=(1<<m)+1;f<1<<(m+1);f+=2){
  let ok=true;for(let d=1;2*d<=m&&ok;d++)for(let x=1<<d;x<1<<(d+1);x++)if(!mod(f,x)){ok=false;break;}
  if(ok)break;
 }
 const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x>>m)x^=f;}return z;};
 const pow=(x,n)=>{let y=1;while(n){if(n&1)y=mul(x,y);n>>=1;x=mul(x,x);}return y;};
 return {f,mul,pow};
}
const sum=A=>A.reduce((a,b)=>a^b,0);
function pairs(A){const p=new Set();for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 const s=A[i]^A[j];if(!s||p.has(s))return null;p.add(s);
}return p;}
const q=32,F=gf(10),S=Array.from({length:q*q-1},(_,i)=>i+1).filter(x=>F.pow(x,q+1)===1);
const [a,b]=S.filter(x=>x!==1&&F.pow(x,3)===1);
const H=S.filter(x=>x!==a&&x!==b&&x!==1).map(x=>x^1);

function rank(A){
 const U=[];for(let x of A){while(x&&U[31-Math.clz32(x)])x^=U[31-Math.clz32(x)];if(x)U[31-Math.clz32(x)]=x;}
 return U.filter(Boolean).length;
}
function check(C,r,n){
 if(C.length!==r||sum(C)!==0||!pairs([0,...C])||rank(C)!==r-n)throw Error("bank");
 return [n,r,rank(C)];
}
const rows=[[0,[...H]],...[[0,1019,910,116],[0,942,4,754,838,543],[0,11,797,369,582,547,149,662],[0,264,526,484,709,364,391,472,818,551]].map(Z=>{
 const U=S.filter(x=>x!==1),B=U.concat(Z.map(x=>x|1024));
 if(!pairs(B)||sum(B))throw Error("two layers");
 const mark=U[0];return [Z.length,B.filter(x=>x!==mark).map(x=>x^mark)];
})];
const results=rows.map(([k,C])=>k===0?check(C,30,20):check(C,31+k,20+k));
const chen=[43,869,855,263,591,241,901,829,749,431,473,451,333,417,125,649,531,551,763,151,91,1,62,922,2,4,8,16,32,64,128,256,512];
check(chen,33,23);
console.log({results,budget22:[32,33],circleModulus:F.f,delete:[a,b]});
```
