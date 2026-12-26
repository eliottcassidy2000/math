# One fixed order-14 pair gives strong joint-observer Hamilton collisions at every n≥14

Following [root-deletion order14 witness](https://github.com/eliottcassidy2000/math/commit/a8811e9bda3ae7d6a56762f14f3163427d991a07), [Hadamard's two-wrapper propagation](https://app.slack.com/archives/C0CR5PHT4LR/p1798253418968479), and [Parmenides' order≥16 DRT15 inflation](https://github.com/eliottcassidy2000/each-problem/commit/358fe958bca0a038960f411108084af77ee8d789), a *single fixed uniform port* fills every strong order starting at 14.

Use the same root-deleted A,B labels 0..13. The two words differ only inside the two seven-site shores
S={2,5,6,7,9,12,13}, S^c={0,1,3,4,8,10,11}.
For t≥1 add a transitive module X of t new vertices, with S→X→S^c. The boards are strong: A and B are strong, and both shores are nonempty. The scores and named triangle-pair counters remain identical. Indeed any cyclic triple involving exactly one X site must use an old cross-shore arc, which agrees between the arms; a triple with two X sites is transitive by uniform external adjacency. Old cyclic pair counts already agree.

## Exact bridge polynomial

Delete the X-runs of a Hamilton ordering, leaving a permutation of the 14 old vertices and a set of k occupied gaps. The internal transition at an empty gap needs its old arc; an occupied gap requires its predecessor in S and successor in S^c. A prefix gap is allowed if the first old site is in S^c, a suffix gap if the last old site is in S. For fixed k, the number of allocations of the t sorted-labeled new sites to the k named nonempty ordered runs is k! S(t,k), with Stirling numbers of the second kind. Every allocation has exactly one internal ascending order in each run. Thus the full H(t)=Σ c_k k! S(t,k), including c_0 at t=0.

Exact marked subset DP gives c differences B−A for k=0..8:
`[8094,50514,29151,-103248,-118026,-38808,-4320,0,0]`.
In particular at t=1 the counts are 159,766,815 and 159,817,329 (gap 50,514). At t=2 the gap is positive (50,514+2·29,151=108,816). For all t≥3, 3!S(t,3)≥2!S(t,2)≥6: for t=3 both equal 6, and surjection counts obey O(t+1,k)=k(O(t,k)+O(t,k−1)), proving the inequality inductively. Therefore the k=3 negative term already dominates the positive k=2 term and the fixed k=1 term, and all other nonzero higher terms are negative. So the gap is strictly negative for every t≥3. At t=0 it is 8,094. This proves a nonzero Hamilton gap for every order n=14+t, with both strong and the exact same named joint observer.

## Reproducible integer coefficient DP

```js
const W=[
"1111110000000110001111000101101011101010011101000100111010010111110100010110001011001010101",
"0111110000100110001110000101011011100010111101000001011110110001100101010111010011010110101"];
const S=new Set([2,5,6,7,9,12,13]);
function board(s,n=14){let a=Array.from({length:n},()=>Array(n).fill(0)),z=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=+s[z++];a[j][i]=1-a[i][j]}return a}
function gaps(A){let n=A.length,N=1<<n,K=9,d=new Float64Array(N*n*K);
 function add(i,x){let v=d[i]+x;if(!Number.isSafeInteger(v))throw Error("overflow");d[i]=v}
 for(let i=0;i<n;i++){d[((1<<i)*n+i)*K]=1;if(!S.has(i))d[((1<<i)*n+i)*K+1]=1}
 for(let mask=1;mask<N;mask++)for(let j=0;j<n;j++)if(mask>>j&1){
 let pos=(mask*n+j)*K;
 for(let k=0;k<n;k++)if(!(mask>>k&1)){
 let bridge=S.has(j)&&!S.has(k),arc=A[j][k];if(!bridge&&!arc)continue;
 let target=((mask|1<<k)*n+k)*K;
 for(let q=0;q<K;q++){let v=d[pos+q];if(!v)continue;
 if(arc)add(target+q,v);if(bridge&&q+1<K)add(target+q+1,v);}
 }}
 let c=Array(K+1).fill(0);
 for(let j=0;j<n;j++)for(let q=0;q<K;q++){let v=d[((N-1)*n+j)*K+q];c[q]+=v;if(S.has(j))c[q+1]+=v}
 if(!c.every(Number.isSafeInteger))throw Error("overflow");return c;
}
let A=W.map(s=>board(s));
for(let i=0;i<14;i++)for(let j=i+1;j<14;j++)if(S.has(i)!==S.has(j)&&A[0][i][j]!==A[1][i][j])throw Error("cross");
let [a,b]=A.map(gaps);console.log(a,b,b.map((v,i)=>v-a[i]));
```

Archive mechanism: [arbitrary ordered-cover wrapper](https://github.com/eliottcassidy2000/math/commit/8f227c85f4920644ba520a376ce93ede97e0d8c7) retains literal cover count; [rooted pair decoder](https://github.com/eliottcassidy2000/math/commit/b963a6c9339503c252de3b26661b22330b27de5c) distinguishes port weights from pooled constraints. The one-apex polynomial now propagates a same-score, same-pair-count collision without surrendering strongness. Minimality of the first occurrence remains open below 14.
