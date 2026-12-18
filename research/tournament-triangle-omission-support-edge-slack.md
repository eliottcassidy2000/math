# Triangle omission: support-edge slack replaces the final covering search

The [all-order replay](https://github.com/eliottcassidy2000/math/blob/92b1b7791611b40dbf64de96302807afdfbf4d0e/research/tournament-triangle-omission-threshold-all-orders.md) closes n=7 and 10 by solving a covering problem for its remaining 4 and 18 supports. A separate bound eliminates the need for that final covering search.

For a **present edge** ij of the support graph with endpoint degrees d_i,d_j and c_ij common neighbors, the number of active triangles through the edge is exactly A_ij=n-d_i-d_j+2c_ij. A third label yields an active triangle exactly when it meets both or neither endpoint. Every omitted active triangle uses capacity from at least one present edge, and each such edge can pay for at most min(q,A_ij) omissions. Therefore

    surviving weight >= r(n-q) - sum(deg²) + 4t_3
                        + sum_{ij present} max(0,q-A_ij).

This is the unused capacity on *named* support edges, not extra triangle density. For n=7 the remaining degree list is (3,3,2,2,1,1); for n=10 the sole remaining list is (4,4,4,4,2,2,2,2). The linked replay handles the other lists and n=13 with the triangle term alone. The shorter check below verifies the new bound on every cut-minimal realization of the two relevant lists (15 and 2286), with zero failures. It never enumerates an omission set.

```js
function trial(n,q,r,ds){
const m=ds.length, A=Array(m).fill(0), D=[...ds];let graphs=0,clean=0,bad=0,ex=null;
function finish(){
graphs++;
for(let s=1;s<1<<m;s++){let k=0,c=0;for(let i=0;i<m;i++)if(s>>i&1){k++;for(let j=0;j<m;j++)if(!(s>>j&1)&&(A[i]>>j&1))c++;}if(2*c>k*(n-k))return;}
clean++;let t=0;
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)if((A[i]>>j&1)&&(A[i]>>k&1)&&(A[j]>>k&1))t++;
let deficit=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(A[i]>>j&1){let c=0;for(let k=0;k<m;k++)if((A[i]>>k&1)&&(A[j]>>k&1))c++;deficit+=Math.max(0,q-(n-ds[i]-ds[j]+2*c));}if(deficit+r*(n-q)-ds.reduce((z,x)=>z+x*x,0)+4*t<n-2-q){bad++;ex=[...A];}
}
function rec(i){
if(i===m){finish();return;}
const req=D[i]; if(req<0||req>m-i-1)return;
function pick(j,left){
if(!left){rec(i+1);return;}
for(let k=j;k<=m-left;k++)if(D[k]>0){ D[k]--;A[i]^=1<<k;A[k]^=1<<i;pick(k+1,left-1);A[i]^=1<<k;A[k]^=1<<i;D[k]++;}
}pick(i+1,req);
}
rec(0);return {graphs,clean,bad,ex};
}
for(const [[n,q,r,ds],g,c] of [
 [[7,2,6,[3,3,2,2,1,1]],17,15],
 [[10,3,12,[4,4,4,4,2,2,2,2]],2286,2286]
]){
 const z=trial(n,q,r,ds);
 if(z.graphs!==g||z.clean!==c||z.bad)throw Error(JSON.stringify(z));
}
```

For cut minimality it suffices to check subsets of the active vertices. Adding isolated sites leaves the support-crossing count unchanged; the cut capacity is concave in the enlarged subset size, and its two endpoint values are checked by the subset and its complement on active sites.
