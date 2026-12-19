# Exact strong prime-lane threshold for at least two rotating seven-orbits

The least prime p for which a strong tournament of Hamilton path count 7p admits an order-seven automorphism moving at least two orbits is **2,158,693**. At the threshold every such tournament has exactly fourteen vertices, and there are exactly **two** isomorphism classes, exchanged by converse. This upgrades [Euler's fourteen-vertex census](https://github.com/eliottcassidy2000/math/blob/49002cdf6d87b3563b24280eaaaf9d725fc91c4d/research/euler-chan-pak-two-rotating-orbits-exact-threshold.md) to unrestricted tournament order.

## An order-preserving merging bound

For *any* disjoint induced tournaments A and B in T, H(T)≥H(A)H(B). Start with a directed Hamilton path of A. Insert vertices of a directed Hamilton path of B in their given order, each after its preceding B-vertex. A first B-vertex can be inserted anywhere. At each later insertion the preceding B-vertex beats the new vertex, so scan the suffix for the first vertex the new vertex beats; insert before it (or append if there is none). The relative order in both original paths survives. Their pair is recovered by restriction, giving the product bound.

If all cross masks between moving orbits are constant, independent rotations act, so 49 divides H and the case is not on this prime lane. Thus some pair of moving orbits interacts nonuniformly. It induces a strong core S with H(S)/7≥671191 (H(S)≥4698337). A third moved orbit would give H(T)/7 ≥ 671191·175 = 117458425 by the product bound. This leaves exactly two moved orbits at all competing counts.

## Fixed outsiders cost more than the first prime

A fixed outsider either attaches uniformly to S or beats one moving orbit and loses to the other. In the latter case let H' be the count after insertion. For each S-path, the number of legal slots is 1 plus the number of consecutive arcs from the shore beaten by the outsider to the shore beating it. Thus H'/7 is exactly the core count plus the total marked crossings divided by seven. To compute both directions, the same subset DP tracks path count and two additive crossing totals. Starting just at vertex 0 and vertex 7 gives all three quotient counts directly by common rotation. Across the 288 charts its exact minimum for a mixed insertion is **2,695,086**, larger than 2,158,693.

If all outsiders are uniform relative to S, strong connectivity forces a pair a,b with S→a→b→S. The paths P,a,b and a,b,P and b,P,a give three extensions of each S-path P. Splitting P at any of its thirteen internal cuts and inserting a,b gives thirteen more, all distinct. Thus H(T)/7≥16·671191, again larger than the first prime. These cases exclude every larger strong witness at or below the threshold.

## Two classes

At the threshold the automorphism group is C7, by free action on Hamilton paths and the absence of permutations of order p on fourteen vertices. Thus any isomorphism between counted witnesses must conjugate the unique cyclic group to itself. On the two orbits it is a common multiplier and independent translations, optionally interchanging the orbits. The lifted census has four normalized hits; under these chart changes, two classes remain. Canonical keys with the two skew sets written as sorted digits and the cross mask as a decimal integer are **123|135|103** and **123|135|12**. Reversing all arcs swaps the two. The replay checks the core minimum, the mixed insertion cutoff, the first prime and the exact class count.

```js
(function(){
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function scan(a){
 const n=14,M=(1<<n)-1,N=(M+1)*n,D=new Float64Array(N),X=new Float64Array(N),Y=new Float64Array(N);
 for(let i of [0,7])D[(1<<i)*n+i]=1;
 for(let s=1;s<=M;s++)for(let i=0;i<n;i++){const k=s*n+i,p=D[k];if(!p)continue;const x=X[k],y=Y[k];
 for(let z=a[i]&~s;z;z&=z-1){const b=z&-z,j=31-Math.clz32(b),t=(s|b)*n+j;D[t]+=p;X[t]+=x+(i<7&&j>=7?p:0);Y[t]+=y+(i>=7&&j<7?p:0);}}
 let h=0,x=0,y=0;for(let i=0;i<n;i++){const k=M*n+i;h+=D[k];x+=X[k];y+=Y[k];}return [h,x,y];
}
const skew=Array.from({length:8},(_,z)=>[1,2,3].map((d,i)=>(z>>i&1)?7-d:d));const rot=z=>((z<<1)&127)|(z>>6);
let best=[Infinity], best1=[Infinity], min=[Infinity],min1=[Infinity],all=[];
for(const L of [[1,2,3],[1,2,4]])for(const R of skew)for(let z=1;z<127;z++){
 let ok=true;for(let i=rot(z);i!==z;i=rot(i))if(i<z){ok=false;break;}if(!ok)continue;
 const a=Array(14).fill(0);for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(L.includes(d))a[i]|=1<<j;if(R.includes(d))a[i+7]|=1<<(j+7);if(z>>d&1)a[i]|=1<<(j+7);else a[j+7]|=1<<i;}
 const [h,x,y]=scan(a), rec=[L,R,z,h,x,y];all.push(rec);
 if(h<min[0])min=[h,rec];if(h<best[0]&&prime(h))best=[h,rec];
 for(const d of [x,y]){if(h+d<min1[0])min1=[h+d,rec];if(h+d<best1[0]&&prime(h+d))best1=[h+d,rec];}
}
const mod=x=>(x%7+7)%7;
function canon(L,R,mask){let out=[];for(const swap of [false,true])for(let c=1;c<7;c++)for(let t=0;t<7;t++){let bits=0;for(let i=0;i<7;i++)if(swap?!(mask>>mod(-i)&1):(mask>>i&1))bits|=1<<mod(c*i+t);const go=a=>a.map(i=>mod(c*i)).sort((a,b)=>a-b).join("");out.push(go(swap?R:L)+"|"+go(swap?L:R)+"|"+bits);}return out.sort()[0];}
const keys=[...new Set(all.filter(x=>x[3]===best[0]).map(([l,r,z])=>canon(l,r,z)))].sort();
if([min[0],min1[0],best[0],all.length].join()!=="671191,2695086,2158693,288"||keys.join()!=="123|135|103,123|135|12")throw Error("census");
return {min,min1,best,keys};

})();
```
