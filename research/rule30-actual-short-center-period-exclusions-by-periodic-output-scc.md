# A finite-output criterion excludes 74 short center necklaces for the actual Rule 30 impulse

For the actual one-cell Rule 30 orbit, the right strip plus the moving left edge exclude **74 primitive center-period necklaces of length at most 14**, using ten enforced right sites and no restriction on site 11. The numbers excluded at lengths 1 through 14, up to cyclic rotation, are

    2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 7, 9, 21, 30.

These are sufficient exclusions, not a classification of all available or impossible periods. In particular the actual period-two question remains open. The method extends the [sparse-zero mask exclusions](https://github.com/eliottcassidy2000/math/blob/89d26b7d637f7a994d5f491520cfea4bb72aabd4/research/rule30-excludes-sparse-zero-center-period-families.md) and the [sparse-one component sieve](https://github.com/eliottcassidy2000/math/blob/ce592d8eab4a7f04c531b7b0e99f4c437f34ac84/research/rule30-sparse-one-period-exclusions-and-alternating-density-tori.md) because the surviving mask may differ by component, be nonzero, and have a period strictly longer than the center.

## A periodic output in each component is enough

Fix a candidate periodic center word c of length p. For strip width w, use vertices (phase, state) with 2^w states. The phase advances by one each step, and the two transitions use the two allowed values at site w+1. Label a vertex by the retained bit at that time: the lowest state bit when c=0 and zero when c=1.

For each cyclic strongly connected component, take the word read by any internal directed cycle and reduce it to its primitive period U. Assign a residue modulo |U| to every vertex in the component, starting at the selected cycle vertex. Require every internal edge to advance this residue by one and every vertex label to equal its indicated position in U. These are finite exact checks. If they hold, every path that stays in the component reports a cyclic repetition of U, regardless of how it branches internally. Every infinite strip path eventually stays in some such component. The two periods do not need to agree: combine p and |U| by taking a common multiple.

The left inverse then rules out the actual finite impulse. Its center and its retained right mask over the future determine the entire starting left half-row. Shifting by an eventual common period would produce identical left half-rows at two different times, while their occupied left edges are at different sites. This uses the actual finite-support outer edge and does not assume the right exterior is itself periodic or finitely modeled.

Some concrete certificates:
- For center necklace **00000011**, all cyclic components have nonzero period-eight masks (up to phase, 01111110, 10011111 and 11110001). It is not a “mask forced to zero” example.
- For center necklace **0000000101011**, some components give a period-13 mask and another gives primitive period **26**. The exclusion requires allowing the longer common clock.
- Both constant center words are excluded. The two length-eight exclusions are 00000011 and 01111111. Failure of the width-ten criterion is not evidence that any surviving necklace occurs in the actual orbit.

The [exact torus lifting criterion](https://github.com/eliottcassidy2000/math/blob/b9c2c2391988ad7d57034fda66ac2d172e93a5ef/research/rule30-periodic-center-mask-exact-lifting-and-gap-three.md) answers the different question of whether a *specified* periodic center/mask pair has a whole-line time-periodic lift. Here we allow all exterior bits and exclude center periods when every component emits some periodic mask.

Archive connections: [whole-language period tests for Rule 150](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) suggest separating exact periodicity from rare recurrence; [the conditional Gilbreath pivot window](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) distinguishes one common continuation from marginal passes; [the three companion cuts](https://github.com/eliottcassidy2000/math/blob/fc0c8fafa933c277a6829be7592717bfb9517bbd/research/gilbreath-three-backup-cuts-protect-the-noisy-pivot.md) suggest tracking compatibility by a graph rather than counting possible observations independently.

## Standalone replay

~~~js

function necklaces(p){
 const out=[];
 for(let v=0;v<(1<<p);v++){const w=v.toString(2).padStart(p,"0");let ok=true;for(let j=1;j<p;j++)if(w.slice(j)+w.slice(0,j)<=w){ok=false;break;}if(ok)out.push(w);}
 return out;
}
function tester(w){
 const N=1<<w,M=N-1, F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const tr=Array.from({length:2},(_,c)=>Array.from({length:N},(_,s)=>[F(s,c,0),F(s,c,1)]));
 return (pat)=>{
  const p=pat.length,V=N*p,adj=new Int32Array(2*V),label=new Uint8Array(V);
  for(let i=0;i<p;i++){const b=(i+1)%p*N,c=+pat[i];for(let j=0;j<N;j++){const a=i*N+j,z=tr[c][j];adj[2*a]=b+z[0];adj[2*a+1]=b+z[1];label[a]=c?0:(j&1);}}
  const ix=new Int32Array(V).fill(-1), lo=new Int32Array(V),live=new Uint8Array(V),sta=[],comp=new Int32Array(V).fill(-1),S=[];
  let idx=0;
  function dfs(a){
   ix[a]=lo[a]=idx++;sta.push(a);live[a]=1;
   for(let j=0;j<2;j++){const b=adj[2*a+j];if(ix[b]===-1){dfs(b);lo[a]=Math.min(lo[a],lo[b]);}else if(live[b])lo[a]=Math.min(lo[a],ix[b]);}
   if(lo[a]===ix[a]){const C=[];for(;;){const b=sta.pop();comp[b]=S.length;C.push(b);live[b]=0;if(a===b)break;}S.push(C);}
  }
  for(let i=0;i<V;i++)if(ix[i]===-1)dfs(i);
  const addr=new Int32Array(V).fill(-1);
  const periods=[];
  for(let z=0;z<S.length;z++){const C=S[z],root=C[0]; if(C.length===1&&adj[2*root]!==root&&adj[2*root+1]!==root)continue;
   let seq=[],map=new Map(),a=root;
   while(!map.has(a)){map.set(a,seq.length);seq.push(label[a]);a=comp[adj[2*a]]===z?adj[2*a]:adj[2*a+1];}
   seq=seq.slice(map.get(a));const Q=seq.slice();
   for(let d=1;d<=Q.length;d++)if(Q.length%d===0&&Q.every((x,i)=>x===Q[i%d])){seq=Q.slice(0,d);break;}
   const m=seq.length,T=[a];addr[a]=0;periods.push(seq.join(''));
   for(let i=0;i<T.length;i++){const v=T[i],r=addr[v];if(label[v]!==seq[r])return {excluded:false};
    for(let j=0;j<2;j++){const b=adj[2*v+j];if(comp[b]!==z)continue;const s=(r+1)%m;
     if(addr[b]===-1){T.push(b);addr[b]=s;}else if(addr[b]!==s)return {excluded:false};
    }
   }
  }
  return {excluded:true,periods};
 };
}
const W=tester(10),C=[];
for(let p=1;p<=14;p++)C.push(necklaces(p).filter(x=>W(x).excluded).length);
if(String(C)!=="2,0,0,0,0,0,0,2,0,3,7,9,21,30")throw Error(C);
const p8=W("00000011"),p13=W("0000000101011");
if(!p8.excluded||!p8.periods.every(x=>x.length===8&&x.includes("1"))||
   !p13.excluded||!p13.periods.some(x=>x.length===26))throw Error("nonzero or doubled mask");
console.log({counts:C,p8,p13});
~~~
