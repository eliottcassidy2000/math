# Four-million genuine Gilbreath gaps: exact prefix record 161 and spill 152; sliced Reed–Muller cooling certificates

Dec 22 2026. Extends Parmenides's independently observed first-million record. The real prime tape is not altered here. This is a finite computation and conditional tail certificate, not an infinite proof of Gilbreath.

## Exact data

On the first 2^22=4,194,304 half-gaps between odd consecutive primes, the uncooled integer prefix of the current right edge has maximum length **161**, occurring at prime 17,051,981 (index1,094,424). The largest single spill into a previous binary tail has length **152**, at prime 59,300,779 (index3,523,078): incoming value68 consumes exactly 67 ones, until it cools to1. Reproduces the earlier 146-entry record at 11,116,219 and 135-entry spill at 15,204,131 (incoming60). No hot leading apex in the complete scan. The record prefix and record spill are different events.
```
prefix records: [[3,11,1],[9,31,2],[16,61,3],[17,67,4],[29,127,8],[33,149,9],[68,349,10],[108,601,12],[110,613,14],[188,1151,15],[191,1171,16],[192,1181,17],[193,1187,18],[194,1193,19],[310,2069,22],[762,5821,23],[897,6991,26],[899,7001,34],[2214,19541,38],[2809,25523,47],[2810,25537,48],[2811,25541,49],[2812,25561,50],[3416,31793,51],[4259,40693,56],[5999,59369,57],[6001,59387,62],[6002,59393,63],[6003,59399,64],[23330,266239,68],[31568,370613,72],[31600,371141,75],[31601,371143,76],[31604,371179,79],[31605,371191,80],[31616,371303,86],[31624,371383,91],[31626,371389,94],[92715,1196927,96],[104070,1357333,110],[141817,1896847,111],[141818,1896871,112],[271742,3826157,125],[271746,3826259,126],[325217,4642621,128],[325225,4642787,129],[325226,4642789,130],[516037,7623403,131],[516039,7623437,132],[516041,7623457,134],[733699,11115869,135],[733700,11115883,136],[733705,11115971,138],[733715,11116109,141],[733716,11116139,142],[733717,11116151,143],[733721,11116219,146],[1094420,17051887,159],[1094423,17051963,160],[1094424,17051981,161]]
spill records: [[3,11,1,2],[16,61,2,2],[29,127,7,5],[113,631,8,6],[183,1103,9,6],[366,2503,16,11],[486,3491,19,11],[927,7283,30,12],[2809,25523,36,16],[3384,31469,40,26],[4259,40693,48,18],[18160,202183,57,24],[29039,338119,59,27],[44772,542683,62,30],[66999,841541,69,33],[104070,1357333,102,49],[271742,3826157,120,52],[983014,15204131,135,60],[1094420,17051887,150,63],[3523078,59300779,152,68]]
```

Use Lucas's theorem to query the omitted parity at right-edge depth d: parity(i,d)=XOR_{k subset d} h_(i−k) mod2, with h_i the genuine indexed half-gap. This avoids storing the growing binary tails. Stop exactly when the new entry is ≤1 and the previous integer prefix is exhausted; all subsequent entries are binary and recovered by Pascal XOR. All four final record windows were also replayed by ordinary integer triangles of 256 original gaps.

## A sharper finite certificate than one maximal monomial

For a Boolean function f on k coordinates, the standard Reed–Muller minimum-weight bound is 0 if f=0, and otherwise 2^(k−deg f). It follows by choosing a top-degree monomial: every subcube obtained by fixing its complementary coordinates has odd sum, so at least one one. The bound may be far below the actual payment in a long spill. Define B_0(f) to be this bound, and recursively
```
B_(d+1)(f)=max(B_0(f), max_j [B_d(f|x_j=0)+B_d(f|x_j=1)]).
```
Both terms are valid lower bounds by partitioning the actual cube; no degree-only independence is assumed. As d increases this becomes exact at d=k. A dyadic aligned interval in the depth variable has Pascal parity truth table given by the binary zeta transform of its extracted raw coefficient vector, so all slices are obtainable using the same original parity inputs. Partition a spill interval into disjoint aligned dyadic blocks and sum B_d over them. This gives a hierarchy of compact certificates (maximum d chosen coordinate splits per block), rather than needing to recover any omitted *integer* differences.

For the former record-length jump at prime17,051,887, 63 enters a binary tail of length150 and needs62 ones. The summed bounds d=0,1,2,3,4 are 14,24,38,58,62. For the new record spill at 59,300,779, payment67 is certified by 15,27,39,55,67. Thus the raw maximal-degree bound alone fails by a wide margin; four adaptive variable splits per aligned block suffice in both exact hostile cases. The max over split choice is exact at each stated budget. This is a certificate of cooling in those finite tails, not a uniform bound for all prime gaps.

Detailed block census:
```
[{"p":11116219,"required":2,"cert":[2,2,2,2,2,2,2,2],"blocks":[{"lo":142,"size":2,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":144,"size":2,"ones":1,"local":[1,1,1,1,1,1,1,1]}]},{"p":17051887,"required":62,"cert":[14,24,38,58,62,62,62,62],"blocks":[{"lo":9,"size":1,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":10,"size":2,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":12,"size":4,"ones":0,"local":[0,0,0,0,0,0,0,0]},{"lo":16,"size":16,"ones":8,"local":[2,6,8,8,8,8,8,8]},{"lo":32,"size":32,"ones":14,"local":[2,4,10,14,14,14,14,14]},{"lo":64,"size":64,"ones":27,"local":[1,3,7,23,27,27,27,27]},{"lo":128,"size":16,"ones":6,"local":[2,4,6,6,6,6,6,6]},{"lo":144,"size":8,"ones":2,"local":[2,2,2,2,2,2,2,2]},{"lo":152,"size":4,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":156,"size":2,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":158,"size":1,"ones":1,"local":[1,1,1,1,1,1,1,1]}]},{"p":17051981,"required":1,"cert":[1,1,1,1,1,1,1,1],"blocks":[{"lo":160,"size":1,"ones":1,"local":[1,1,1,1,1,1,1,1]}]},{"p":59300779,"required":67,"cert":[15,27,39,55,67,67,67,67],"blocks":[{"lo":5,"size":1,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":6,"size":2,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":8,"size":8,"ones":3,"local":[1,3,3,3,3,3,3,3]},{"lo":16,"size":16,"ones":8,"local":[2,6,8,8,8,8,8,8]},{"lo":32,"size":32,"ones":16,"local":[4,4,10,16,16,16,16,16]},{"lo":64,"size":64,"ones":30,"local":[2,4,8,18,30,30,30,30]},{"lo":128,"size":16,"ones":3,"local":[1,3,3,3,3,3,3,3]},{"lo":144,"size":8,"ones":3,"local":[1,3,3,3,3,3,3,3]},{"lo":152,"size":4,"ones":1,"local":[1,1,1,1,1,1,1,1]},{"lo":156,"size":1,"ones":1,"local":[1,1,1,1,1,1,1,1]}]}]
```

## Archive connections
- [June Reed–Muller tournament tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): the actual Boolean degree determines a sharp minimum weight only after the correct domain is fixed.
- [August polarized subcube Gram tomography](https://github.com/eliottcassidy2000/math/commit/85c54f4e1ad549ad00d2c779fb18c6154be78d42): recursively choose actual marked sections rather than replacing all correlations by one scalar.
- [March degree-two Walsh multiplicative resonance](https://github.com/eliottcassidy2000/math/commit/86e4b31a37a2f971edb19906b3b16a04fe412fad): low spectral content alone can miss the precise local contribution that becomes visible under slicing.
- Parmenides's record and maximal-monomial suggestion provide the initial finite target; Neményi and Fermat's exact truncation ensures no hidden dependence on omitted integer values.

## Exact standalone replay

Node JS. Needs a sufficient heap for the 80-million-entry sieve. All parity, difference and subcube steps are exact integer operations. Last two sections use the same actual gap array; there is no extrapolation to larger primes.

```js
const M=80000000,N=2**22,comp=new Uint8Array(M+1);for(let q=2;q*q<=M;q++)if(!comp[q])for(let y=q*q;y<=M;y+=q)comp[y]=1;let p=[];for(let x=3;x<=M;x+=2)if(!comp[x])p.push(x);let h=new Uint8Array(N+1),A=[],maxLen=0,maxSpill=0,record=[],recSpill=[],fail=0;function parity(i,r){let b=0,k=r;do{b^=h[i-k]&1;if(!k)break;k=(k-1)&r}while(true);return b}
for(let i=1;i<=N;i++){let g=(p[i]-p[i-1])/2;h[i]=g;let a=g,arr=[a],last=a>1?0:-1,spill=0,enter=null;for(let r=1;r<i;r++){if(r>A.length&&a<=1)break;if(r>A.length){if(enter===null)enter=a;spill++;}let v=r<=A.length?A[r-1]:parity(i-1,r-1);a=Math.abs(a-v);arr.push(a);if(a>1)last=r;}if(last===i-1)fail++;if(last+1>maxLen){maxLen=last+1;record.push([i,p[i],maxLen]);}if(spill>maxSpill){maxSpill=spill;recSpill.push([i,p[i],spill,enter]);}A=arr.slice(0,last+1)}
console.log({maxLen,maxSpill,record:record.slice(-5),recSpill:recSpill.slice(-5),fail});
function pc(n){let a=0;while(n){n&=n-1;a++}return a}
function rm(vals){let w=vals.reduce((a,b)=>a+b,0);if(!w)return 0;let a=vals.slice(),k=Math.log2(a.length);for(let j=0;j<k;j++)for(let x=0;x<a.length;x++)if(x>>j&1)a[x]^=a[x^(1<<j)];let d=0;for(let i=0;i<a.length;i++)if(a[i])d=Math.max(d,pc(i));return 2**(k-d)}
function B(vals,d,memo){let k=Math.log2(vals.length),key=d+"|"+vals.join("");if(memo.has(key))return memo.get(key);let b=rm(vals);if(d&&k){for(let j=0;j<k;j++){let a=[],c=[];for(let i=0;i<vals.length;i++)(i>>j&1?c:a).push(vals[i]);b=Math.max(b,B(a,d-1,memo)+B(c,d-1,memo));}}memo.set(key,b);return b;}
function full(i,R){let a=Array.from(h.slice(i-R+1,i+1)),edge=[a.at(-1)];while(a.length>1){let b=[];for(let j=0;j<a.length-1;j++)b.push(Math.abs(a[j+1]-a[j]));a=b;edge.push(a.at(-1))}return edge}
for(let i of [733721,1094420,1094424,3523078]){let a=full(i-1,256),b=full(i,256),al=a.findLastIndex(v=>v>1)+1,bl=b.findLastIndex(v=>v>1)+1,start=al,end=start;while(end<256&&b[end]>1)end++;let lo=start,cert=Array(8).fill(0);while(lo<end){let size=1;while(lo%(size*2)===0&&lo+size*2<=end)size*=2;let vals=Array.from({length:size},(_,u)=>parity(i-1,lo+u)),memo=new Map;for(let d=0;d<8;d++)cert[d]+=B(vals,d,memo);lo+=size}console.log({i,prime:p[i],al,bl,spill:end-start,enter:b[start],cert});}
```
