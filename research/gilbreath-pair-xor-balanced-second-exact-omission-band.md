# Sharp balanced pair-XOR omission counts in the second band

[Hadamard's first extra omission](https://github.com/eliottcassidy2000/math/blob/27317b98f27e3fba41959c8e58432e44c7166c49/research/gilbreath-pair-xor-balanced-first-extra-omission.md) treats the first rung beyond the regular-shore band. Let both mask shores have even size s≥6. A bank queries a distinct set of edges of K_(2s); its guarantee is the minimum retained cut over subsets that meet both shores oddly. Set the required cut size to D=4s−4−t. **Throughout s−1≤t≤floor((4s−4)/3), the exact maximum number of omissions is**
```
st/2 + (t+2−s).
```
This is a parity-observation result on integer templates, not a statement about consecutive primes. The usual correction rule is 2e+h<D for e lies and h flagged erasures.

## Mixed-pair upper bound

Write H for the omitted graph and a,b for its maximum degrees on the two shores. A mixed pair u,v gives deg(u)+deg(v)−2·1_(uv omitted)≤t, so a+b≤t+2.

* If a+b≤t, at most st/2 omissions are possible.
* Otherwise put δ=a+b−t (one or two). All degrees above a−δ on the first shore must be adjacent in H to any chosen maximizing vertex on the second, and hence there are at most b such first-shore vertices. Each adds at most δ above baseline. The mirror bound holds on the other shore. Thus the total omitted degree is at most s(t−δ)+δ(t+δ). For t≥s−1 this is maximized by δ=2 and gives the stated count.

In particular, attainment of the bound forces δ=2 and a complete omitted block between exactly b maximum-degree vertices on the first shore and a on the second. Outside this block the omitted degrees must be exactly a−2 and b−2.

## Construction: the cores are complete, the leftovers need cross edges too

Choose a=ceil((t+2)/2), b=floor((t+2)/2), and omit the complete b-by-a bipartite block. Each block vertex is now saturated at its prescribed degree. The residual shore sizes are L=s−b and R=s−a, with L=R or R+1. Both residual shores start as cliques. Set r=t+1−s. Their vertices need r more edges beyond their within-shore clique degrees.

* For even t, the residual shores have equal size R. Omit r cyclic perfect matchings between them.
* For odd t, r is even, and the first residual shore has one extra vertex. Omit r cyclic perfect matchings between an R-by-R subpair. Join the extra vertex to r distinct vertices of the second residual shore. Reinsert a matching among those r second-shore vertices (each loses one within-shore omission and gains one from the extra vertex). Their final degrees, and every other prescribed degree, are exact.

The condition r≤R follows from 3t≤4s−4 for even t and 3t≤4s−5 for odd t; the latter is automatic in the declared interval because 3t is odd. The resulting maximum degrees are a,b, and any mixed pair not in the complete block has at least one endpoint at its shore's lower degree. Hence every mixed two-site cut retains at least D edges. The degree sum is exactly st+2(t+2−s).

For a larger relevant cut, its smaller side has size k∈[4,s]. It retains at least k(2s−k−a) edges. By concavity check k=4 and k=s. For s≥10 the first bound is at least 4s−12≥3s−4≥D (using a≤s−1), and s−a≥3 gives the second. At s=6 and s=8 the finitely many allowed t are checked below; at s=4 the naive extension can fail, since a mixed four-site cut can undercut the mixed-pair estimate. Thus large cuts genuinely matter outside the proof's scope.

The first extra-omission rung used a high cross block and two untouched cliques. The new band is possible because the leftover vertices also exchange omissions across shores; for the unequal leftover sizes, the reinserted matching exactly balances the degree debt. This is analogous to preserving a marked boundary while reassigning its internal incidences, not a transfer to a prime-gap estimate.

```js
function build(s,t){let a=Math.ceil((t+2)/2),b=t+2-a,L=s-b,R=s-a,r=t+1-s;let H=[];for(let i=0;i<b;i++)for(let j=0;j<a;j++)H.push([i,s+j]);for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)H.push([b+i,b+j]);for(let i=0;i<R;i++)for(let j=i+1;j<R;j++)if(!(L>R&&j<r&&i%2===0&&j===i+1))H.push([s+a+i,s+a+j]);for(let i=0;i<R;i++)for(let j=0;j<r;j++)H.push([b+i,s+a+(i+j)%R]);if(L>R)for(let j=0;j<r;j++)H.push([b+R,s+a+j]);return H;}
function audit(s,t){let H=build(s,t), d=Array(2*s).fill(0);for(let [i,j]of H){d[i]++;d[j]++}let min=Infinity,Z;for(let S=0;S<1<<(2*s-1);S++){let a=0,b=0;for(let j=0;j<2*s;j++)if(S>>j&1){if(j<s)a++;else b++}if(!(a%2&&b%2))continue;let m=(a+b)*(2*s-a-b)-H.filter(([i,j])=>((S>>i)^(S>>j))&1).length;if(m<min){min=m;Z=[a,b,S]}}return [s,t,H.length,s*t/2+t+2-s, min,4*s-4-t,Z,d];}
for(const [s,t] of [[6,5],[6,6],[8,7],[8,8],[8,9]]){
 const [,,edges,want,demand,target]=audit(s,t);
 if(edges!==want||demand!==target)throw Error([s,t,edges,want,demand,target]);
}
for(let s=6;s<=80;s+=2)for(let t=s-1;3*t<=4*s-4;t++){
 const H=build(s,t),d=Array(2*s).fill(0),cross=new Set;
 for(const [i,j]of H){d[i]++;d[j]++;cross.add(i*2*s+j);}
 if(H.length!==s*t/2+t+2-s||cross.size!==H.length)throw Error("count");
 for(let i=0;i<s;i++)for(let j=s;j<2*s;j++)
  if(d[i]+d[j]-2*Number(cross.has(i*2*s+j))>t)throw Error([s,t,i,j]);
}
```
