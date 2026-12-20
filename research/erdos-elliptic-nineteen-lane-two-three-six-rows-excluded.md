# Nineteen lanes cannot have exactly two or three weight-six CM rows

In the [three-erasure size-19 reduction](https://github.com/eliottcassidy2000/math/blob/de22cedc8b02b61219240932eda841f527cb7a19/research/erdos-elliptic-three-erasure-nineteen-lane-even-projection.md), suppose exactly two or three of the nine named rows have weight six. The tight incidence count forces every lane column to be a pair or triple. All row pairs meet once, except pairs of six-rows, which meet twice. Exhausting the corresponding exact multigraph covers excludes **both** cases.

## Pair skeletons

With three six-rows, the pair columns form a simple 2-regular graph on nine names. Its four possible cycle decompositions are 9, 6+3, 5+4, and 3+3+3. Fix each representative and try all 84 choices of the three weight-six names. With two six-rows, their degrees in the pair graph are three, while every other vertex has degree two. The degree-three vertices belong to the same component by the handshaking lemma. Suppress its degree-two paths. There are only two resulting multigraphs: a theta with three connecting paths, or a barbell with two loops and one connecting path. Before suppression, at most one theta path is a single edge, and each barbell loop is a cycle of length at least three. Any other component is a simple cycle of size at least three. Sum the path lengths to the prescribed core size and attach the leftover cycles. This gives 20 marked pair skeletons. The two distinguished degree-three vertices are labeled 0 and 1; interchanging them cannot change any test.

For each pair skeleton, subtract its edge multiplicities from the required pair intersections, leaving a graph with edge demands one or two. Each triple satisfies one unit on each of its three edges. Take an edge remaining positive and branch over each available triple through it whose three demands are positive; no triple may repeat, as the trace lanes are distinct. Every completion has at least one such triple, so the branching is exhaustive. Test every completed bank by the full and split minimum-distance tests: each relevant nonzero linear functional needs at least four lanes evaluating to one. This is exactly the criterion for spanning after any three erasures.

The replay visits 50 completed search leaves for the two-six case and 1947 for the three-six case. Leaf counts can repeat the same set when an edge with two remaining demands is covered in different orders. No completed bank passes. The global 19 versus 20 question is still open.

~~~js
function threeSix() {
const pop=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
const types=[[9],[6,3],[5,4],[3,3,3]],out=[];
for(const type of types){
  let edges=[],l=0;for(const n of type){for(let j=0;j<n;j++)edges.push([l+j,l+(j+1)%n]);l+=n;}
  const tri=[], by=Array.from({length:81},()=>[]);
  for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){const e=[9*i+j,9*i+k,9*j+k],t=tri.length;tri.push([1<<i|1<<j|1<<k,e]);for(const u of e)by[u].push(t);}
  let covers=0,hits=0,classes=0,nodes=0,good=null;
  for(let M=0;M<512;M++)if(pop(M)===3){
    const a=new Int8Array(81);for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)a[9*i+j]=1+Number(!!(M>>i&1)&&!!(M>>j&1));
    for(let [u,v] of edges){if(u>v)[u,v]=[v,u];a[9*u+v]--;}
    const used=new Uint8Array(tri.length),b=[];
    function rec(rem){
      nodes++;
      if(!rem){
       covers++;const V=edges.map(([i,j])=>(1<<i)|(1<<j)).concat(b.map(x=>tri[x][0]));
       for(let c=-1;c<9;c++){
        const S=c<0?V:V.filter(x=>!(x>>c&1));
        for(let t=1;t<512;t++){
         if(c>=0&&(t>>c&1))continue;let u=0;for(const x of S)u+=pop(t&x)%2;
         if(u<4)return;
        }
       }
       hits++;good=V;return;
      }
      let opts=null;
      for(let i=0;i<a.length;i++)if(a[i]){
       const o=by[i].filter(t=>!used[t]&&tri[t][1].every(e=>a[e]>0));
       if(o.length<a[i])return;if(!opts||o.length<opts.length)opts=o;
      }
      for(const t of opts){used[t]=1;b.push(t);for(const j of tri[t][1])a[j]--;rec(rem-1);for(const j of tri[t][1])a[j]++;b.pop();used[t]=0;}
    }
    const before=covers;rec(10);if(covers>before)classes++;
  }
  out.push({type,covers,hits,classes,nodes,good});
}
return out;}
function twoSix() {
const pop=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
const types=[],out=[];
function cycle(n){return n===0?[[]]:n<3?[]:n===6?[[6],[3,3]]:[[n]];}
for(const style of ["theta","barbell"])for(let a=1;a<=9;a++)for(let b=a;b<=9;b++)for(let d=1;d<=9;d++){
 if(style==="theta"&&(b===1||d<b))continue;
 if(style==="barbell"&&a<3)continue;
 const rem=10-a-b-d;if(rem<0)continue;
 for(const tail of cycle(rem))types.push([style,a,b,d,tail]);
}
for(const type of types){
  const [style,a,b,d,tail]=type;let edges=[],l=2;
  function path(u,v,n){for(let j=1;j<n;j++){edges.push([u,l]);u=l++;}edges.push([u,v]);}
  if(style==="theta"){path(0,1,a);path(0,1,b);path(0,1,d);}
  else{path(0,0,a);path(1,1,b);path(0,1,d);}
  for(const n of tail){const v=l++;path(v,v,n);}
  if(l!==9||edges.length!==10)throw Error(JSON.stringify(type));
  const tri=[], by=Array.from({length:81},()=>[]);
  for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){const e=[9*i+j,9*i+k,9*j+k],t=tri.length;tri.push([1<<i|1<<j|1<<k,e]);for(const u of e)by[u].push(t);}
  let covers=0,hits=0,classes=0,nodes=0,good=null;
  for(const M of [3]){
    const a=new Int8Array(81);for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)a[9*i+j]=1+Number(!!(M>>i&1)&&!!(M>>j&1));
    for(let [u,v] of edges){if(u>v)[u,v]=[v,u];a[9*u+v]--;}
    const used=new Uint8Array(tri.length),b=[];
    function rec(rem){
      nodes++;
      if(!rem){
       covers++;const V=edges.map(([i,j])=>(1<<i)|(1<<j)).concat(b.map(x=>tri[x][0]));
       for(let c=-1;c<9;c++){
        const S=c<0?V:V.filter(x=>!(x>>c&1));
        for(let t=1;t<512;t++){
         if(c>=0&&(t>>c&1))continue;let u=0;for(const x of S)u+=pop(t&x)%2;
         if(u<4)return;
        }
       }
       hits++;good=V;return;
      }
      let opts=null;
      for(let i=0;i<a.length;i++)if(a[i]){
       const o=by[i].filter(t=>!used[t]&&tri[t][1].every(e=>a[e]>0));
       if(o.length<a[i])return;if(!opts||o.length<opts.length)opts=o;
      }
      for(const t of opts){used[t]=1;b.push(t);for(const j of tri[t][1])a[j]--;rec(rem-1);for(const j of tri[t][1])a[j]++;b.pop();used[t]=0;}
    }
    const before=covers;rec(9);if(covers>before)classes++;
  }
  out.push({type,covers,hits,classes,nodes,good});
}
return out;}
const a=twoSix(),b=threeSix();
if(a.length!==20||b.length!==4||a.concat(b).some(x=>x.hits)
 ||a.reduce((n,x)=>n+x.covers,0)!==50||b.map(x=>x.covers).join()!=="264,577,80,1026")throw Error("replay mismatch");
console.log(a,b);
~~~
