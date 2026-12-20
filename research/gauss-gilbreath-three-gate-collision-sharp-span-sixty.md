# The strict three-gate syndrome collision has sharp span 60

[Euclid's span-66 witness](https://github.com/eliottcassidy2000/abstract-structures/blob/fd27e692789a96ec7c73e32929a978cbeddeab02/abstract-concepts/gilbreath-actual-prime-three-gate-syndrome-collision.md) can be improved to **span 60**, and no shorter span is possible. This is for six consecutive odd primes in strict chambers, matching every mod-eight prime mark, changing exactly the named gates (2,0),(2,1),(3,0), and with source-vector difference ±4z(z−1)^2 in the shift notation.

Two starts, both 7 mod 8, are **1,653,439** and **388,903**. Their relative offsets are
```
0,12,30,34,58,60
0,28,30,34,58,60.
```
Only one interior site moves, by 16. Their source coefficient vectors on p_j/2 are (1,1,−2,−2,1,1) and (1,−3,6,−6,1,1), and their half-gap apices are **1 and 5**. The entire mod-four source response agrees, even though the mod-eight response sees the change. The third-, fourth-, and higher comparison rows here have no tie ambiguity; all comparison signs are strict in both lists. Trial division of every site in each closed interval verifies consecutiveness.

## Global short-span certificate

Enumerate positive five-part half-gap compositions for each even span through 60. Any six consecutive odd primes starting above 11 must miss some residue class at each of 3,5,7,11 (translate the protected offsets by the start). Bucket survivors by relative mod-eight marks and compare only sign masks differing at the specified gates. The signed linear map is computed directly alongside the gap differences. There are no matching pairs below 60 and exactly two at 60 in this wheel, both realized by actual prime blocks (the other relative offset pair is (0,12,18,28,30,60) versus (0,12,26,36,38,60), with starts 182029 and 1743701). The small exceptional starts 3,5,7,11 all have at least one tied comparison in their six-prime windows, so none can qualify.

```js
function scan(max){const out=[];const maskGoal=(1<<0)|(1<<1)|(1<<4);const target=[0,-4,8,-4,0,0];
function canon(g){const a=g.slice(),Z=a.map((_,i)=>Array.from({length:6},(_,j)=>j===i?-1:j===i+1?1:0));let k=0,w=0;for(let t=4;t>0;t--)for(let i=0;i<t;i++){const z=a[i+1]-a[i];if(z===0)return null;const s=z<0?-1:1;if(z<0)w|=1<<k;k++;a[i]=Math.abs(z);Z[i]=Z[i].map((x,j)=>s*(Z[i+1][j]-x));}return [w,Z[0],a[0]];}
function wheel(p,qs){return qs.every(q=>new Set(p.map(x=>x%q)).size<q);}
for(let h=5;h<=max;h++){const K=new Map(), sols=[];let seen=0;
function dfs(n,g){if(g.length===4){if(n<1)return;g=[...g,n];const p=[0];g.forEach(t=>p.push(p.at(-1)+2*t));if(!wheel(p,[3,5,7,11]))return;const z=canon(g);if(!z)return;seen++;const [w,vec,apex]=z;const res=p.map(x=>x%8).join("");for(const other of K.get(res+":"+(w^maskGoal))??[]){let ref=vec.map((v,i)=>v-other[2][i]);if(ref.every((x,j)=>x===target[j])||ref.every((x,j)=>x===-target[j]))sols.push([other,[p,w,vec,apex]]);}
const k=res+":"+w;if(!K.has(k))K.set(k,[]);K.get(k).push([p,w,vec,apex]);return;}
for(let i=1;i<=n-(4-g.length);i++)dfs(n-i,[...g,i]);}
dfs(h,[]);out.push([2*h,seen,sols.length,sols.slice(0,10)]);}
return out;}
const R=scan(30);
if(R.some(([s,_,n])=>s<60&&n)||R.at(-1)[2]!==2)throw Error("short span");
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [b,offsets] of [[1653439,[0,12,30,34,58,60]],[388903,[0,28,30,34,58,60]],[182029,[0,12,18,28,30,60]],[1743701,[0,12,26,36,38,60]]]){
 if(Array.from({length:61},(_,j)=>j).filter(j=>prime(b+j)).join()!==offsets.join())throw Error("adjacency");
}
```

The [formal three-gate relation](https://github.com/eliottcassidy2000/math/blob/5e040ec2cbed39f7fec3a86bac172f7ef83e5045/research/nemenyi-gilbreath-full-source-pascal-gate-syndrome.md), the [separate second-carry minimum span](https://github.com/eliottcassidy2000/math/blob/6be6c621e3cf9727fe4e084edc8151fa90a3480b/research/lagrange-gilbreath-depth-seven-second-carry-global-span-50.md), and the [one-site two-cone test](https://github.com/eliottcassidy2000/math/blob/01627e4491eb3ee55a65aafd758969fe8f823992/research/littlewood-gilbreath-one-site-two-cone-mod-eight.md) recover different information. Here the shock is at a single input, but it crosses three gates while leaving the entire first syndrome unchanged. These are interior windows, not Gilbreath counterexamples.
