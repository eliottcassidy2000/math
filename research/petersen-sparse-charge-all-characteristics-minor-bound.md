# Sharp Petersen charge degree at every prime and the K5 contraction bound

Use [Gauss's sparse-bond criterion](https://github.com/eliottcassidy2000/math/blob/0f63b46aed4345e64d1c2a299ac0f7b51210e1a9/research/gauss-sparse-charge-probe-bonds-blocks-sharp-field-degree.md) and [Hadamard's complete-host bound](https://github.com/eliottcassidy2000/math/blob/b8ac63e4f5ef8af4aa6ebde2aad00dcbde265ad3/research/tournament-spanning-dummy-sharp-frobenius-field-degree.md). The sharp additive field degree for the Petersen host is
```
p          2   3   5   7   p≥11
degree     5   3   2   2     1 .
```
This extends the known binary calculation. Moreover contracting its five spokes gives K5, yielding the structural lower bound ceil(4/(p−1)). For every p≤7 the actual bond arrangement costs one more coordinate than this K5 lower bound. The distinction between the visible minor and its named lift is essential.

## Connected minors give lower bounds

On any connected vertex contractions sum the charges on each contracted branch set. If a bond has connected shores in the resulting graph, its unions in the original host have connected shores as well, by the branch-set connectivity and the indicated surviving edges. Thus the induced charge on a connected contraction minor satisfies all its bond tests. Edge deletion, when the remaining host is connected, can only remove bond shores. A connected minor obtained also by vertex deletions can be treated by absorbing any unused vertices into its branch sets along a rooted forest, then deleting the unwanted edges. This proves monotonicity under connected minors. In Petersen, contract each spoke pairing the outer pentagon with its inner star. The two cycles induce complementary edge sets on the five contraction slots and recover K5 exactly. The complete-host degree theorem now supplies the bound.

## Exact replay at the four small characteristics

Use the standard named vertex order 0,…,9 with root 9. Encode charges as base-p digits in F_p^d; addition is digitwise. Witness rows give the nine nonroot charges and the separately computed root:
```
p  d   nonroot charges                  root   lower replay nodes
2  5   1,2,1,4,8,4,1,11,16               16      393 at d=4 (Gauss)
3  3   1,1,3,1,3,5,9,9,9                  1      187 at d=2
5  2   1,1,1,1,5,5,5,5,5                  1       17 at d=1
7  2   1,1,1,1,1,1,1,7,7                 35      106 at d=1
```
For p≥11 take nine equal charges 1 and root −9. Each root-free nonempty shore has between one and nine vertices and cannot sum to zero.

The lower replay is exhaustive under linear changes of the charge coordinates, not permutations of unnamed vertices. Given rank r on the already assigned coordinates, the next nonzero charge is either any nonzero vector in their span, or, if independent, can be normalized to the next unit vector by a change fixing that span. Thus the available integer codes are exactly 1,…,min(p^r,p^d−1). Each bond is checked as soon as its largest named vertex is assigned. The following complete replay checks the claimed lower counts and upper witnesses.
```js
const G=Array(10).fill(0);
function edge(i,j){G[i]|=1<<j;G[j]|=1<<i;}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i,i+5);edge(i+5,5+(i+2)%5);}
function connected(m){
 let q=m&-m,s=q;
 while(q){const b=q&-q;q^=b;const a=G[31-Math.clz32(b)]&m&~s;s|=a;q|=a;}
 return s===m;
}
const B=Array.from({length:9},()=>[]);
for(let m=1;m<512;m++)if(connected(m)&&connected(1023^m))B[31-Math.clz32(m)].push(m);
if(B.flat().length!==191)throw Error("bond count");
function add(x,y,p,d){
 let a=0;for(let j=0;j<d;j++){a+=(x%p+y%p)%p*p**j;x=Math.floor(x/p);y=Math.floor(y/p);}
 return a;
}
function search(p,d){
 let visited=0;const path=[], S=new Uint16Array(512);
 function go(i,r){
   visited++;if(i===9)return path.slice();let b=1<<i;
   for(let v=1;v<=Math.min(p**r,p**d-1);v++){
     for(let j=0;j<b;j++)S[j+b]=add(S[j],v,p,d);
     if(B[i].some(j=>!S[j]))continue;
     path[i]=v;const q=go(i+1,r+Number(v===p**r));if(q)return q;
   }
   return null;
 }
 const w=go(0,0);return [w,visited];
}
for(const [p,d,count,w,root] of [
 [2,5,393,[1,2,1,4,8,4,1,11,16],16],
 [3,3,187,[1,1,3,1,3,5,9,9,9],1],
 [5,2,17,[1,1,1,1,5,5,5,5,5],1],
 [7,2,106,[1,1,1,1,1,1,1,7,7],35]
]){
 const [lo,n]=search(p,d-1),[hi]=search(p,d);
 if(lo||n!==count||String(hi)!==String(w))throw Error("sharp degree");
 if(add(w.reduce((x,y)=>add(x,y,p,d),0),root,p,d))throw Error("root charge");
}
```
For a finite bank of primes these charges can be realized by one integral coefficient lift of degree five using Hadamard's CRT recipe; unused coordinates in larger additive spaces stay zero. That is finite simultaneous comparison, not a field embedding assertion or global descent.

Archive transfers: the [Petersen-to-K5 marked contraction](https://github.com/eliottcassidy2000/math/blob/67f6bd81ec4813a72f3cccdfc73ce71984fa3758/research/koizumi-moore-two-layer-integral-defect.md) distinguishes a named edge lift from its five slots; the [rooted tournament ladder](https://github.com/eliottcassidy2000/math/commit/b02d6b5a1963f071d51bcebc0f643ca2f137808b) keeps the root while normalizing the allowed symmetry; and [physical cut codes](https://github.com/eliottcassidy2000/math/blob/cef60d50c6af48194603be2f46def17d733f0a67/research/koizumi-cycle-smith-physical-complete-graph-cut-code.md) distinguish having the relevant cuts from having only a dimension count. One additional additive coordinate is the exact price of lifting all Petersen bonds at the four small primes.
