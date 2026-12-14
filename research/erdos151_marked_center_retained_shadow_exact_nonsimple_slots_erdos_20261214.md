# Erdős #151: stronger marked-center shadow bounds from exact nonsimple charges

**Restricted theorem.** At degree nine and order at least 40, let i be the number of isolated link sites of a maximum-degree center, B their exterior shadow, and q an upper bound on the number of nonisolated full-degree parents with a free contact outside the shadow. If B is at most the table entry, a safe ten-set exists. For example, with **three free neighbors**, **a shadow of eight** is now allowed even with no restriction on the other marks. With two free neighbors, five other touched parents allow a shadow of four, and four allow a shadow of five; with one free neighbor and six other touched parents, an empty shadow suffices. These are sufficient conditions, not counterexample thresholds.

| i | Certified B for q = 0, 1, …, 9−i |
|---|---|
|1|3, 2, 2, 1, 1, 0, 0, –, –|
|2|7, 6, 5, 5, 5, 4, 4, 4|
|3|10, 10, 9, 9, 9, 8, 8|
|4|14, 14, 14, 13, 13, 13|
|5|17, 17, 17, 16, 16|
|6|21, 21, 20, 20|
|7|24, 23, 23|
|9|29|

This refines the [shadow ledger](https://github.com/eliottcassidy2000/math/blob/0f94fffa5d58891563c9cf4107938b8e9dcd3360/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md) and its [codegree](https://github.com/eliottcassidy2000/math/blob/343e9065a18e32ea6b878237a9cefacd947ade4c/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md) and [exact small-support](https://github.com/eliottcassidy2000/math/blob/28b23cb6d5426edfa5b1ea06eab275eb6fdd9606/research/erdos151_touched_center_shadow_exact_support_ceiling_20261214.md) variants. The unrestricted [problem](https://conjectures.io/problems/erdos151-erdos-151) remains open.

## Retain the cost of both outside contacts

Use the earlier ledger's notation with one change: the symbol Q in code is the promised upper bound on q, and q inside each row is the actual count after restricting to an arbitrary subset of exactly u=30−B eligible outsiders. This lets a certificate at that u apply to all larger orders. The isolated parents are retained in every exchange, and eligible outsiders avoid them. Write x=m−w for nonsimple parents, A for usable mates, f=u−A−t−k for double-free outsiders. At most C ordinary outsiders use exactly two contacts, each on a different nonsimple link edge. Let L=m(d−1)−2e−D be the available total contacts and h=2(u−k)−A−t the lower bound on free contacts. The full total contact demand is at least 2u−w+t+k−c when c ordinary outsiders have exactly two contacts, equivalently h+3k−c+(A−w)+2t. So at least c₀=max(0,h+3k+(A−w)+2t−L) clean outsiders are forced.

Let Z upper-bound the number of double-free incidences at nonsimple parents. Among nonsimple parents at most min(x,y+q) can have a free contact; this gives one capacity bound. An independent bound is x(d−2)−2c₀, because each nonsimple parent has v and a link neighbor, and every forced two-contact ordinary outsider takes **two** nonfree contacts there. Subtract A−w from the smaller bound, for the extra usable mates' free contacts. This recovers contact locations rather than just their sum.

A support with a usable endpoint cannot repeat: omit the two endpoints and insert both double-free outsiders and that endpoint's usable mate. The newcomers are pairwise nonadjacent (they share the free parent), and the usable mate has at most one retained T-contact, which is nonfree. Thus at most wx double-free outsiders cross the simple/nonsimple split. Any f−g outsiders not wholly simple spend two nonsimple incidences except those crossing. In particular
```text
g ≥ f − floor((Z + min(Z,wx))/2).
```
Also, letting a=m−A, nonsimple-only supports with a usable endpoint number at most binom(x,2)−binom(a,2), and those with two nonusable endpoints use at most floor(a(d−2)/2) representatives. If a≤1 every nonsimple pair is unique, and the c₀ distinct clean edges are forbidden support pairs. This gives the independent packing bound for g in the code.

## At two nonsimple parents a clean outsider constrains the support shape

If x=2 and c₀>0, those two parents form a link edge and its ordinary outsider W has exactly those two contacts. No double-free support joins them. A crossing support from either nonsimple parent to simple r forces W–M_r to be free: remove that parent and r and insert W, the representative, and M_r. W's sole retained contact is nonfree; among the newcomers the only possible adjacency is W–M_r, so failure forces that edge to be free.

The simple parents reached by crossing supports are therefore an independent set in the simple-support graph: an edge between two of their mates would make a triangle with W. With g≤ex(w), there are at least f−ex(w) crossing supports, and at most two per simple parent. The replay retains that minimum independent-set size when testing the support ceiling. This is the same shared-endpoint idea as the [common-extender atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos151-common-extender-multiple-link-edges.md), but here the common ordinary outsider removes an entire class of support edges.

## Couple to all exact-two outsiders and the link cut

The [all-contact shadow proof](https://github.com/eliottcassidy2000/math/blob/6267fa76167fdc44c29fe34e271d4cc95c8b48e5/research/erdos151_touched_center_all_contact_shadow_20261214.md) does not need both contacts to be free to use an exact-two outsider in a support. If both parents are simple the outsider must in fact be double-free: an ordinary two-contact outsider cannot touch a simple parent, and a one-free usable outsider at a simple parent would be a second usable mate there. Thus the same g simple-simple support edges are counted both ways. There are at least f+(A−w)+c₀ exact-two outsiders in total.

The replay enumerates the number a_X of link edges within the nonsimple sites and a_C across the simple/nonsimple cut. These give nonsimple exterior capacity Y=x(d−1)−2a_X−a_C (even before degree deficits), and at most wx−a_C crossing exact-two supports. A crossing link edge cannot be a support: its two contacts would both be nonfree, making a two-contact ordinary outsider touching a simple parent. Both arguments above therefore use Y rather than the coarser x(d−2), and wx−a_C rather than wx. In the nonsimple-only packing bound, at least max(0,a_X−binom(m−A,2)) forbidden link pairs have a usable endpoint and can be removed from its simple-pair capacity. Accounting for the actual cut gives a further gain, e.g. shadow 17 with five isolated neighbors and at most one other touched parent.

## Repeated pairs form a matching

The [repeat-matching observation](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md) tightens the nonsimple count further. Three representatives on one pair replace those two parents, and two doubled pairs sharing a parent replace their three parents by four representatives. In either case every newcomer clique is extended by the common omitted parent. Thus repeated pairs form a matching, each with exactly two representatives. Among double-free outsiders only pairs of nonusable parents can repeat, so there are at most binom(x,2)−a_X+floor((m−A)/2) nonsimple-only double-free outsiders. In the all-contact version, at most floor(x/2) repetitions are possible. In that version keep ordinary representatives on nonsimple link edges distinct from the others: ordinary exact-two representatives occupy such edges, whereas a nonordinary exact-two representative cannot use one because it has a free contact. This yields the second pair-count bound in the replay without simply deleting the ordinary representatives' positions. The exact link-cut test and the repeat-matching screen together give, for example, shadow 14 with four isolated neighbors and two other touched parents, and shadow 17 with five isolated neighbors and two other touched parents.

## Exact replay

The support graphs are triangle-free and K2,3-free by the [six-cell argument](https://github.com/eliottcassidy2000/math/blob/53c1922999419333bc80eb8f670ec6b833000e51/research/erdos151_no_touch_all_degrees_from_nine_20261214.md), which uses no host degree cap for the rectangle obstruction. The enumerator forbids a new edge when it creates a triangle or a third common neighbor. For a specified independent set of size j, suppress the edges inside the first j labeled vertices, which loses no possibilities up to relabeling. Zero simple sites is checked directly via the zero extremal ceiling. The replay also retains inequality (1) of the earlier ledger and the host-degree wedge moment.

```js

function exTet(w,z=0){
 const K=[];for(let a=0;a<w;a++)for(let b=a+1;b<w;b++)if(b>=z)K.push([a,b]);
 const N=new Int32Array(w);let best=0;
 function at2(n){return !!(n&(n-1));}
 function back(i,e){
   if(e+K.length-i<=best)return;
   if(i===K.length){best=e;return;}
   let [a,b]=K[i];
   if(!(N[a]&N[b])){
     let ok=true;
     for(let x=0;x<w;x++)if(((N[b]>>x&1)&&at2(N[a]&N[x]))||((N[a]>>x&1)&&at2(N[b]&N[x])))ok=false;
     if(ok){N[a]^=1<<b;N[b]^=1<<a;back(i+1,e+1);N[a]^=1<<b;N[b]^=1<<a;}
   }
   back(i+1,e);
 }
 back(0,0);return best;
}
const ex=Array.from({length:9},(_,n)=>exTet(n));
const independent=Array.from({length:9},(_,n)=>Array.from({length:n+1},(_,j)=>exTet(n,j)));
function gate(d,m,u,Q,all=false){
 const s=m*(d-2)-m%2-2*u, S=[];
 for(let q=0;q<=Q;q++)for(let w=0;w<=Math.min(m,u);w++)for(let y=Math.max(-q,-w);y<=s;y++){
  const x=m-w,D=w+y;
  if(x>y&&(d-3)*x-(d-4)*y>3*s+2*(m%2)+(d-1)*q)continue;
  for(let p=0;p<=Math.floor((s-y)/2);p++){
   const e=Math.ceil(m/2)+p;
   if(e>m*(m-1)/2)break;
   const C=Math.min(x*(x-1)/2,e-Math.ceil(w/2)),L=m*(d-1)-2*e-D;
   const maxFree=Math.min((d-3)*Math.min(D,m-q)+(d-2)*q,L);
   const rich=Math.min(x,y+q);
   for(let A=w;A<=Math.min(m,D+q,u);A++)
   for(let t=0;t<=Math.min(u-A,s-y-2*p);t++)
   for(let k=0;k<=Math.min(u-A-t,s-y-t-2*p+C);k++){
     let f=u-A-t-k,c=Math.min(k,C),h=2*(u-k)-A-t;
     if(h>maxFree||h+3*k-c+(A-w)+2*t>L)continue;

     const mustClean=Math.max(0,h+3*k+(A-w)+2*t-L);
     const nonusable=m-A;
     let admitted=false, minG=Infinity;
     for(let cross=0;cross<=Math.min(w*x,e)&&!admitted;cross++)
     for(let eX=mustClean;eX<=Math.min(x*(x-1)/2,e-cross)&&!admitted;eX++){
       const eS=e-cross-eX;
       if(eS>w*(w-1)/2||2*eS+cross<w||2*eX+cross<x)continue;
       const Y=x*(d-1)-2*eX-cross, across=w*x-cross;
       const outside=Math.min((d-3)*rich+Math.min(q,rich),Y-2*mustClean)-(A-w);
       if(outside<0)continue;
       const inside=x*(x-1)/2-eX+Math.floor(nonusable/2);
       let g=Math.max(0,
          f-Math.floor((outside+Math.min(outside,across))/2),
          f-across-inside,
          f+(A-w)+mustClean-Math.floor((Y+Math.min(Y,across))/2),
          f+(A-w)-across-(x*(x-1)/2-eX+Math.floor(x/2)));
       if(g>ex[w])continue;
       if(x===2&&mustClean>0){
         let indep=Math.max(0,Math.ceil((f-ex[w])/2));
         if(indep>w||g>independent[w][indep])continue;
       }
       if(w){let a=Math.floor(2*g/w),b=2*g-a*w;
         if((w-b)*a*(a+1)+b*(a+1)*(a+2)>2*w*(d-1))continue;
       }
       admitted=true;minG=Math.min(minG,g);
     }
     if(!admitted)continue;
     const g=minG;
     const row={q,p,w,y,A,t,k,g,f};
     if(!all)return [row];
     S.push(row);
   }
  }
 }
 return S;
}
const table=[];
for(let r=1;r<=9;r++){
 const m=9-r;if(m===1)continue;
 table.push(Array.from({length:m+1},(_,q)=>{
   let b=-1;for(let B=0;B<=30;B++){if(gate(9,m,30-B,q).length)break;b=B;}
   return b;
 }));
}

const expected=[[3,2,2,1,1,0,0,-1,-1],[7,6,5,5,5,4,4,4],[10,10,9,9,9,8,8],[14,14,14,13,13,13],[17,17,17,16,16],[21,21,20,20],[24,23,23],[29]];
if(JSON.stringify(table)!==JSON.stringify(expected))throw Error(JSON.stringify(table));
```
