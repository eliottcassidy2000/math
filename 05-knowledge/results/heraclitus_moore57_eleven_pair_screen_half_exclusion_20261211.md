# Eleven clean Moore switch pairs: only the integral, singleton-free branch survives

The [twelve-clean-pair case](https://github.com/eliottcassidy2000/math/commit/6f2eeb8201518de182ff74dace767737abc527d8) is excluded in the six-unit-high 289-switch profile of the conditional Gewirtz matching bank. At eleven clean pair types there is still only one graph up to isomorphism: K_(2,2,2) with one cross edge deleted. The exhaustive screen below retains only the same two possible transfers as at twelve. The half-integral transfer is excluded. The integral transfer allows **no unclean singleton low**, which differs from the argument needed at twelve. The remaining integral, singleton-free eleven-type case is not excluded here.

## Finite classification

Let J be the graph of selected clean pair types. With eleven edges on six vertices it is connected and nonbipartite (disconnected graphs have at most ten edges and bipartite graphs at most nine). The [pair-anchor rank argument](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd) therefore gives the symmetric half-integral transfer T with row sums one, one common diagonal, and for each column i every pair-sum along J integral in [0,2], zero on an edge containing i. For the doubled matrix those edge sums belong to {0,2,4}; traversing an odd walk of length at most nine through the column's own vertex gives |2T_ii|≤18. Such a walk comes from a shortest path to a shortest odd cycle and return, and fits six vertices. Exhaust all 1,365 labeled eleven-edge graphs and every allowed doubled diagonal. Exactly 180 graphs pass, and each has exactly two matrices. The complementary graph is a matching M plus one cross edge between two of its parts. The matrices are T=M or T=J_all/2−diag(J₂,J₂,J₂), by direct labeled comparison in the replay.

## The half-integral exclusion still has slack

For any clean type, 3R_(yi) equals the high degree internal to its type at each i in that type. At eleven types H may contain the absent cross edge as well as matching edges, so an internal degree is at most two; integrality still forces R_(yi)=0 there. Thus clean types under the half-integral transfer are still only the empty type, cross pairs and unions of two full parts. For each of the eleven cross-pair anchors, the rectangular quadratic equation gives five low neighbors seeing each high of the third part. Indeed neither anchor high can be adjacent in H to a high in that third part except via the one deleted cross edge. For a pair affected by that extra edge, the count for the relevant high is four instead of five.

This means one must count only the **unaffected** anchors in carrying over the twelve-case proof. If the removed cross edge is uv between parts A and B, an anchor can be affected only when it contains u and its other high is in the third part C, or contains v and its other high is in C. There are at most four affected anchors. If H does not actually contain uv, all eleven furnish two unclean neighbors containing their third part. If H contains uv, seven furnish at least two and four furnish at least one. In the no-singleton case every such neighbor is the unique quad type consisting of the full third part and the two partners of the anchor highs, as in the [twelve-case incidence argument](https://github.com/eliottcassidy2000/math/commit/5d1259a090477e1fde4ba79738adee4b8b117eaf), with internal-high degree term only strengthening its inequality. These distinct quad types cost at least 18·4=72 high incidences; the eleven clean anchors cost 22 more. This exceeds the budget 78, so there must be a singleton.

Every singleton is unclean. Its defect degree is one and it has at least eight singleton low neighbors, again by the same row-sum argument even when its high's degree is two. The two-path count of the previous exclusion therefore forces at least 36 singletons. For each choice of third part, at least one cross-pair anchor is unaffected (at most two affected per third part); hence at least six non-singleton unclean lows are required. Together with eleven clean anchors this leaves at most 33 singleton slots. That excludes the half-integral case without assuming the missing high edge is absent.

## Singleton exclusion for the integral matrix

Use the [sparse singleton rule](https://github.com/eliottcassidy2000/math/commit/6f2eeb8201518de182ff74dace767737abc527d8). An unclean singleton at i is impossible when its partner i' has clean degree four. Thus i' would have to be an endpoint of the deleted cross edge i'j, with clean degree three. The rule then forces the singleton's selected-anchor signature to be the star of j', the matched partner of the other endpoint. But the cross edge i j' is present, so this would make the singleton adjacent to a clean low sharing its own high i. That adjacency is impossible. Thus the integral branch has no unclean singleton. The twelve-type no-singleton screen cannot be applied unchanged: both the missing star read and the possible extra high edge have to be kept.

## Exact replay

~~~js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const edge=(i,j)=>E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
function pairings(S){if(!S.length)return [[]];const [i,...r]=S;
 return r.flatMap(j=>pairings(r.filter(x=>x!==j)).map(m=>[[i,j],...m]));}
const expected=new Map;
for(const m of pairings([0,1,2,3,4,5])){
 const partner=[];for(const [i,j] of m){partner[i]=j;partner[j]=i}
 const M=m.reduce((x,[i,j])=>x|(1<<edge(i,j)),0);
 for(let e=0;e<15;e++)if(!(M>>e&1))
  expected.set(32767^(M|(1<<e)),partner);
}
let graphs=0,passing=0,matrices=0;
for(let mask=0;mask<32768;mask++)if(pop(mask)===11){
 graphs++;
 const J=Array.from({length:6},()=>[]);
 for(let b=0;b<15;b++)if(mask>>b&1){const [i,j]=E[b];J[i].push(j);J[j].push(i);}
 const orders=[];
 for(let c=0;c<6;c++){
  const o=[c];while(o.length<6){
   const j=[0,1,2,3,4,5].filter(x=>!o.includes(x)).sort((x,y)=>
    J[y].filter(l=>o.includes(l)).length-J[x].filter(l=>o.includes(l)).length)[0];
   o.push(j);
  }
  orders.push(o.map((j,i)=>[j,J[j].filter(l=>o.indexOf(l)<i)]));
 }
 let count=0;
 for(let d=-18;d<=18;d++){
  const cols=[];
  for(let c=0;c<6;c++){
   const v=Array(6).fill(0),opts=[];v[c]=d;
   function go(i,sum){
    if(i===6){if(sum===2)opts.push(v.slice());return;}
    const [j,X]=orders[c][i],b=X[0];
    for(let t=0;t<=(b===c?0:2);t++){
     const z=2*t-v[b];
     if(X.some(l=>z+v[l]<0||z+v[l]>2*(l===c?0:2)))continue;
     v[j]=z;go(i+1,sum+z);
    }
   }
   go(1,d);if(!opts.length)break;cols.push(opts);
  }
  if(cols.length<6)continue;
  const seq=[0,1,2,3,4,5].sort((i,j)=>cols[i].length-cols[j].length),V=[];
  function sym(i){
   if(i===6){
    const p=expected.get(mask);if(!p||![-1,0].includes(d))throw Error("extra profile");
    for(let j=0;j<6;j++)for(let k=0;k<6;k++){
     const a=d===0 ? (p[j]===k?2:0) : (j===k||p[j]===k?-1:1);
     if(V[j][k]!==a)throw Error("extra matrix");
    }
    count++;return;
   }
   const j=seq[i];for(const v of cols[j])if(seq.slice(0,i).every(k=>v[k]===V[k][j])){V[j]=v;sym(i+1);}
  }
  sym(0);
 }
 if(count!==(expected.has(mask)?2:0))throw Error("missing profile");
 if(count)passing++;matrices+=count;
}
if(graphs!==1365||passing!==180||matrices!==360)throw Error("totals");
~~~
