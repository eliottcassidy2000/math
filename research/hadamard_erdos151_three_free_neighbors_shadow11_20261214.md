# Three free neighbors may cast an eleven-site shadow

**Restricted Erdős #151 theorem.** In a graph of order at least 40 and maximum degree nine, suppose a degree-nine center has exactly three free neighbors. If the union of their exterior neighbor sets has size at most eleven (or eleven plus n-40), there is a safe ten-set. No condition is imposed on other touched sites. The [previous common-parent bound](https://github.com/eliottcassidy2000/math/commit/eacc76a4761216cbd48dce852521c6e962eed195) allowed a shadow of ten.

Keep all three isolated link sites and only 19 outsiders that avoid them. There are six nonisolated link sites. Under failure, the common-parent exchange bounds each such site's contacts to these outsiders by six, for 36 total. Use the [distinct support and repeat-matching ledger](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md), with each simple parent's two-contact budget also reduced by its one simple mate.

The only remaining row of the integer inequalities is

    link edges 3, simple mates 4,
    link split simple–simple 2, mixed 0, nonsimple–nonsimple 1,
    exact two-contact lower bound 13:
       at most 4 simple supports, 8 mixed supports, 1 nonsimple support.

All three support bounds must be tight. In particular the two nonsimple parents x,y form a link edge with an exact-two outsider W on that pair, and both have mixed supports with all four simple parents. At least one edge in the simple support chart forces the corresponding free edge between two of their mates.

For every simple parent r take the representative D_xr, remove x,r from the neighborhood, and add W,D_xr,M_r. The only retained contact among newcomers is W-y, not free because W and y meet at x. W and D_xr cannot form a free edge because they too meet at x. The mate M_r misses D_xr because both contact r and the mate's contact is free. No triangle can occur among newcomers or across retained sites. Thus the only way to block this exchange is for W-M_r to be free. That would make W adjacent to all four mates by free edges, contradicting their already forced free edge.

The small integer reduction is exact but does not decide 18 usable outsiders (shadow twelve at order forty).


```js

const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=Math.min(t*t,8*t-2*e-loss),T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let a=0;a<=Math.min(e,C(w));a++)for(let b=0;b<=Math.min(e-a,w*x);b++){
   const c=e-a-b;
   if(c>C(x)||2*a+b<w||2*c+b<x)continue;
   const S=Math.min((t-1)*w,7*w-2*a-b),X=Math.min(t*x,8*x-2*c-b);
   for(let h=0;h<=Math.min(U[w],C(w)-a,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-b,S-2*h,X);q++){
    const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-c),Math.floor((X-q)/2));
    if(h+q+g>=T)R.push([e,w,a,b,c,h,q,g,T]);
   }
  }
 }
 return R;
}


const a=residual(6,19,0);
if(JSON.stringify(a)!=="[[3,4,2,0,1,4,8,1,13]]")throw Error(JSON.stringify(a));
console.log(a);
```
