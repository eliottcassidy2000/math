# Exact p and 7p in the cyclic three-shore lane through order-eight cores

The [cyclic three-shore construction](https://github.com/eliottcassidy2000/math/blob/22dbbc448778c039a4c99611a6ced06722a8c20e/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md) with one singleton and one transitive shore of size r has full count (D−H)2^r+3H−D, where H,D are the core's Hamilton path and two-path-cover counts (empty slots allowed). In the [earlier exact sevenfold test](https://github.com/eliottcassidy2000/abstract-structures/blob/a9c047385e111cae68c8bb03add38cee2e0fef19/abstract-concepts/chan-pak-cyclic-three-shore-exact-sevenfold-pair-test.md) through six-vertex cores the only p>=5 prime pairs were 47 and 107. Through seven-vertex cores **only 257** is added, and through eight-vertex cores there are **89 total** prime p. No cutoff on r is used.

Two small new pairs are 257 → 1,799 and 383 → 2,681. Their core data (H,D,r,core order,orientation mask), using lexicographic edge bits from least significant upward, are:
    
    257 : (1,2,8,1,0)           1799 : (25,608,2,7,536640)
    383 : (1,4,7,2,0)           2681 : (97,2584,1,8,10617344)

All four full boards have ten vertices; I independently recomputed their four counts by direct subset DP. More generally the list of p is:

    47, 107, 257, 383, 1019, 1229, 1327, 1553, 1609, 1777, 1789, 2141, 2243, 2423, 2447, 2543, 2609, 2647, 2659, 2753, 2857, 2861, 2909, 2917, 3049, 3251, 3389, 3463, 3559, 3631, 3823, 3881, 3919, 4127, 4219, 4259, 4391, 4463, 4549, 4603, 4889, 4909, 4933, 5077, 5171, 5477, 5659, 5669, 5857, 5881, 6073, 6151, 6449, 6529, 6637, 7159, 7229, 7253, 7703, 8231, 8741, 8761, 9743, 9817, 10253, 10613, 11423, 11689, 12161, 13109, 14563, 14639, 15083, 15619, 15773, 17977, 19009, 20479, 21067, 21569, 23627, 28643, 34259, 39043, 40771, 47659, 55457, 186877, 220861

## The synchronized branch now exists, but yields no primes

Two core profiles now satisfy (H_V,D_V)=7(H_U,D_U): (27,288)→(189,2016) and (27,576)→(189,4032), first appearing at maximal core orders 7 and 8 respectively. Thus both pairs scale exactly by seven at *every* common transitive shore size. Each smaller profile has both entries divisible by 9, however, so this branch contributes no prime p. No inference for larger cores follows.

## How the finite sweep is exhaustive

Generate unlabeled tournaments by adding one vertex to each preceding canonical representative, trying every arc pattern. A canonical representative is found by sorting vertices by outdegree and minimizing the arc mask over permutations within equal outdegree blocks. Counts of distinct cores at sizes 1 through 8 are 1,1,2,4,12,56,456,6880. The cumulative counts of distinct (H,D) profiles are 1,2,4,7,15,39,195,1922. Compute D by summing H(S)H(complement S) over all subsets.

For each pair of profiles write a=D_U−H_U, b=3H_U−D_U, c=D_V−H_V, e=3H_V−D_V, and z=7b−e. Then c2^s−7a2^r=z, with a,c odd. For z nonzero, if r and s differ then min(r,s)=v₂(z); each orientation therefore gives one possible power of two. If r=s, use 2^r=z/(c−7a). For z=0 parity requires r=s and equality is exactly the synchronized branch already handled. This is the earlier three-candidate criterion, not a search bound on transitive shore size.

```js

function canon(A){const n=A.length, groups=Array.from({length:n},()=>[]);A.forEach((v,i)=>groups[v.toString(2).replace(/0/g,"").length].push(i));let best=Infinity,P=[];
 function go(g,m){if(g===n){let z=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)z|=(A[P[i]]>>P[j]&1)<<k;best=Math.min(z,best);return;}if(m===(1<<groups[g].length)-1){go(g+1,0);return;}for(let j=0;j<groups[g].length;j++)if(!(m>>j&1)){P.push(groups[g][j]);go(g,m|1<<j);P.pop();}}go(0,0);return best;}
function decode(n,k){const A=Array(n).fill(0);let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(k>>e++&1)A[i]|=1<<j;else A[j]|=1<<i;}return A;}
function profile(A){const n=A.length,F=1<<n,D=new Uint32Array(F*n),H=new Uint32Array(F);H[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<F;s++)for(let i=0;i<n;i++)if(D[s*n+i]){let q=D[s*n+i];H[s]+=q;let b=A[i]&~s;while(b){let z=b&-b;b^=z;D[(s|z)*n+31-Math.clz32(z)]+=q;}}return [H[F-1],H.reduce((p,v,i)=>p+v*H[(F-1)^i],0)];}
let M=new Set([0]),P=new Map([["1,2",[1,2,1,0]]]),all=[];
for(let n=2;n<=8;n++){const W=new Set;for(const k of M){const A=decode(n-1,k);for(let x=0;x<1<<(n-1);x++){const B=A.map((a,i)=>a|((x>>i&1)?1<<(n-1):0));B.push(((1<<(n-1))-1)^x);W.add(canon(B));}}M=W;for(const k of M){const [h,d]=profile(decode(n,k));if(!P.has(h+","+d))P.set(h+","+d,[h,d,n,k]);}all.push([n,M.size,P.size]);}
const sync=[];for(const U of P.values()){const V=P.get(7*U[0]+","+7*U[1]);if(V)sync.push([U,V]);}


const out=new Set();
function pow2(x){return x>0&&Number.isInteger(Math.log2(x))?Math.log2(x):NaN;}
function prime(p){if(!Number.isSafeInteger(p)||p<5||!(p%2))return false;for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;}
for(const U of P.values())for(const V of P.values()){
 const [h,d]=U,[H,D]=V,a=d-h,b=3*h-d,c=D-H,e=3*H-D,z=7*b-e;
 if(z===0)continue;
 let v=0;while(z%2**(v+1)===0)v++;if(!v)continue;
 function hit(r,s){if(!Number.isInteger(r)||!Number.isInteger(s)||r<1||s<1)return;
  const p=a*2**r+b;if(c*2**s+e!==7*p)throw Error("equality");if(prime(p))out.add(p);}
 const s=pow2((z+7*a*2**v)/c); if(s>v)hit(v,s);
 const r=pow2((c*2**v-z)/(7*a)); if(r>v)hit(r,v);
 const q=pow2(z/(c-7*a)); if(q<v)hit(q,q);
}
if(all.at(-1).join(",")!=="8,6880,1922"||out.size!==89||sync.length!==2)throw Error("census");

```
