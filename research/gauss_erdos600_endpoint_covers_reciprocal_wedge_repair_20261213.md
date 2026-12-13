# Erdős #600: endpoint-only covers and a three-edge repair for reciprocal wedge conflicts

For [Erdős #600](https://www.erdosproblems.com/600), let F_2(n) be the maximum size of a graph with exactly one triangle per edge, and F_3(n) the maximum with either one or two. In a one-page host G set g=F_3(n)-|E(G)|. This is a structural result conditional on a small g, not a proof of the limit. It strengthens the [vertex-disjoint wedge cue](https://app.slack.com/archives/C0CR5PHT4LR/p1797189035916049?thread_ts=1797187280.297689) in a different direction: the discarded set can be required to hit the missing **endpoint pairs**, with no assumption on where their old witnesses are. Read also the [marked borrowed-witness graft](https://github.com/eliottcassidy2000/each-problem/commit/e608898a286209c5f7acc249227302b3a9652ba8) and [candidate-conflict atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/a70f7543890dcfc28a99b2d47e66d2e56cc4e189).

## Endpoint covers
Form H_s(G), s=1 or 2, by making u,v adjacent exactly when uv was a nonedge of G with old codegree in [1,s]. For any matching M of H_s, regard each candidate's triangles via old witnesses as its proposed pages. A triangle with two newly added edges is impossible because M is a matching. Two candidates conflict precisely when they spend a common old edge xy. Since their endpoints are disjoint, x is an endpoint of one candidate and a witness of the other, and y has the complementary roles. For each old witness of a given candidate, at most one other candidate has that witness as an endpoint. The conflict graph therefore has maximum degree s. Greedy coloring provides at least ceil(|M|/(s+1)) candidates that can all be added. Consequently

    matching number of H_s <= (s+1)g.

Taking endpoints of a maximum matching covers H_s. There are thus at most 4g vertices meeting every old codegree-one nonedge, and at most 6g meeting all old codegree-one or two nonedges. Codegrees in both statements are measured in the original graph G. In particular, after excluding the latter endpoints one cannot find *any* pair whose only one or two witnesses are in the excluded set. This is not a claim about codegrees recomputed in the induced remainder.

## Recover the capacity of a reciprocal pair
For s=1 the conflict graph itself is a matching. A conflicting pair can be named ac,bd with unique witnesses b,c, respectively. The four vertices induce the old path a-b-c-d: if ad existed it would supply another witness for ac and bd. Let t be the unique old page on bc. It is outside the path, and neither at nor dt is an old edge, since otherwise t gives an extra witness of ac or bd. Each has at least one old witness, b or c respectively.

If at and dt each have codegree exactly one, **delete bc and add ac, bd, at, dt**, a net gain of three. The old triangle bct is the only triangle lost. The four new triangles are abt, act, bdt, cdt. Indeed the unique old witnesses for each new edge are in the five-vertex patch, and every triangle with two added edges stays within it. Old ab and cd pick up one page each; bt and ct lose one page and pick up two. The inserted rim edges ac and bd have one page, and the inserted spokes at and dt have two. Every other old edge is unchanged. In contrast, deleting bc and adding both conflict chords without replacing the shared triangle would leave bt and ct uncovered.

If a chosen endpoint matching of size k has c reciprocal conflicts and among them q good patches with distinct tips t outside **all** matched endpoints, perform these q repairs simultaneously. For each other conflict choose one of its two edges; insert every unconflicted edge. The good repair patches are disjoint, and all new triangle pages in them are internal. An ordinary insertion consumes only old edges incident to one of its own two endpoints (outside the patches); no triangle can use new edges from distinct endpoint blocks. So a valid gain is

    k-c+2q <= g.

A seven-vertex example is a path of three edge-disjoint triangles with three distinct external tips. All conditions hold on the middle edge and its unique tip.

## Replay
Every one-page labeled host on seven vertices was checked (1,155 including the empty graph). All 5,040 oriented good patches satisfy the cap-two claim.
```js
const pc=x=>x.toString(2).replaceAll("0","").length;
function graph(n,E){const g=Array(n).fill(0);for(let [a,b] of E){g[a]|=1<<b;g[b]|=1<<a}return g;}
function toggle(g,a,b){g[a]^=1<<b;g[b]^=1<<a}
function deg(g,a,b){return pc(g[a]&g[b])}
function valid(g,k){
 return g.every((u,a)=>g.every((_,b)=>!(u>>b&1)||(deg(g,a,b)>=1&&deg(g,a,b)<=k)));
}
function repair(g,a,b,c,d,t){
 const h=g.slice(); for(const [x,y] of [[b,c],[a,c],[b,d],[a,t],[d,t]])toggle(h,x,y);
 if(!valid(h,2)) throw Error("illegal repair");
 return h;
}
const example=graph(7,[[0,1],[1,2],[2,3],[0,5],[1,5],[1,4],[2,4],[2,6],[3,6]]);
if(!valid(example,1)||!valid(repair(example,0,1,2,3,4),2))throw Error("example");
let wedgeHosts=0,ribbons=0;const n=7,E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const g=Array(n).fill(0);
for(let mask=1;mask<2**E.length;mask++){
 let z=mask^(mask-1);for(let e=0;z;z>>>=1,e++)if(z&1)toggle(g,...E[e]);
 if(!valid(g,1))continue;wedgeHosts++;
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++){
   if(new Set([a,b,c,d]).size!==4)continue;
   if(!(g[a]>>b&1)||!(g[b]>>c&1)||!(g[c]>>d&1))continue;
   if((g[a]>>c&1)||(g[b]>>d&1)||deg(g,a,c)!==1||deg(g,b,d)!==1)continue;
   const t=31-Math.clz32(g[b]&g[c]);
   if((g[a]>>t&1)||(g[d]>>t&1))throw Error("not exterior");
   if(deg(g,a,t)!==1||deg(g,d,t)!==1)continue;
   ribbons++;repair(g,a,b,c,d,t);
 }
}
console.log({wedgeHosts,ribbons});
```

Remaining target: force many eligible endpoint pairs or many good reciprocal patches in extremal or near-extremal hosts. A highly saturated region with all nonzero nonedge codegrees at least three is still not reached by the argument.
