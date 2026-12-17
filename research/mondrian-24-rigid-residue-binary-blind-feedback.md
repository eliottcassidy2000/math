# Sharp 16-read Mondrian residue feedback without observing the changed axis

[Ramanujan's high-residue result](https://github.com/eliottcassidy2000/math/blob/1807955e1e1600a726b97c5e8f381e1d58445d18/research/ramanujan-mondrian-24-high-residue-fixed-versus-adaptive.md) reads which side of the first mismatch differs. That metadata is not necessary: a *single bit* saying whether the whole paired residue report matches the target is enough for the same sharp **16 adaptive reads**, with distinct queried tiles and one arbitrary wrong report. This applies under the same full-word rigidity hypothesis, e.g. at width and half-height mod 8192, without an area cap. The exact-side small-area analog for every cap is [here](https://github.com/eliottcassidy2000/math/blob/81d42db863dce9ce8002637fbcf203de28e7eb41/research/mondrian-24-geometric-one-wrong-adaptive-optimum-all-caps.md).

Both boundary vertices on each axis are identified for the cut tests. Every rooted cut is the exact report support of a positive single-axis rival. If a physical rival differs on a named tile j, use the axis that actually differs to select a nonzero residue class of one endpoint but not the other. Its cut contains j and stays within the true report support. The selector is used in the proof, not as data in the decoder. Therefore when the observed mismatch is at j, require two matches somewhere off j in each cut containing j, across **both** axes, and at least one in every cut excluding j. The all-match path must double-cover every cut. Parmenides's [cut census](https://github.com/eliottcassidy2000/abstract-structures/blob/11724ed80d8235211961fbcf53540d736492a839/research/mondrian-24-sparse-residue-reads-versus-directed-certificates.md) and the replay below give a minimum all-match length of 15. Changing the final report of a putative 15-read strategy creates transcripts consistent with both the target and a cut rival; even exact reports cannot avoid that lower bound.

The binary clean path below uses 15 reads. After the first mismatch switch at once to its indicated bank. All matches there certify; a second mismatch always rejects.

| First mismatch (in clean order) | Audit tiles |
|---:|---|
| 21 | 1, 2, 4, 6, 7, 9, 10, 13, 14, 16, 17, 19, 20, 24 |
| 20 | 2, 4, 6, 7, 9, 10, 11, 14, 15, 16, 19, 23, 24 |
| 19 | 1, 2, 4, 6, 7, 9, 10, 11, 14, 15, 16, 23 |
| 18 | 1, 2, 4, 7, 8, 9, 10, 11, 12, 14, 15, 22 |
| 17 | 2, 4, 6, 7, 9, 13, 14, 15, 16, 22, 23 |
| 15 | 1, 2, 3, 5, 7, 9, 11, 14, 16, 23 |
| 14 | 2, 4, 6, 9, 10, 11, 13, 22 |
| 13 | 2, 4, 5, 7, 8, 9, 10, 11 |
| 12 | 2, 4, 6, 9, 10, 11 |
| 9 | 2, 4, 5, 7, 10, 11 |
| 7 | 3, 5, 6, 8 |
| 6 | 2, 4, 5, 8 |
| 4 | 2, 3, 5 |
| 3 | 2, 5 |
| 1 | 2 |

The replay uses all uncontracted rooted cuts (it effectively disables area filtering by admitting every graph cut). No positive layout is enumerated.

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}

const pop0=pop;
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function cuts(G,s,step=1){
 const a=vertices(G),e=G.map(g=>g.map(x=>a.indexOf(x))), result=new Map;
 for(let f=1;f<1<<(a.length-2);f++){
   const f0=f<<1;let d=0,v=0;
   for(let i=0;i<24;i++){
    const [x,y]=e[i];if(((f0>>x)^(f0>>y))&1){d|=1<<i;v=Math.max(v,step*s[i]);}
   }
   if(!result.has(d)||result.get(d)>v)result.set(d,v);
 }
 return result;
}
const X=cuts(V,h),Y=cuts(H,w);
function minimal(ds){let chosen=[];for(const s of [...new Set(ds)].sort((a,b)=>pop(a)-pop(b)))if(!chosen.some(v=>(v&s)===v))chosen.push(s);return chosen;}
function optimize(D,q){
 if(!D.length)return [0,1,0];
 if(D.some(x=>pop(x)<q))return null;
 function explore(k){
  let seen=new Set,hit=new Set;
  function go(s,t){
   if(seen.has(s))return;seen.add(s);let need=0,edge=0,best=24;
   for(const d of D) {
    const n=q-pop(s&d);
    if(n>t)return;
    if(n>0){const m=pop(d&~s);if(m-n<best){need=n;edge=d;best=m-n;}}
   }
   if(!need){hit.add(s);return}
   let m=edge&~s;for(;m;m&=m-1)go(s|(m&-m),t-1);
  }go(0,k);return hit;
 }
 for(let k=q;k<=24;k++){let s=explore(k);if(s.size)return [...s]}
}
const raw=[...X,...Y].filter(([m,e])=>e<=5986);


const all=(1<<24)-1;
const critical=[100000];
const results=[];
for(const C of critical){
 const probes=[X,Y].map(a=>[...a].filter(([,E])=>E<=C).map(([d])=>d));
 const D=minimal(probes.flat()),B=optimize(D,2), budget=pop(B[0])+1;
 const queryMemo=new Map;
let evals=0,subsets=0;
function audit(P,j,a,budget){
 const K=((P*24+Math.clz32(j))*2+a)*20+budget;
 if(queryMemo.has(K))return queryMemo.get(K);
 evals++;
 const used=P|j,t=budget-pop(used), avail=all&~used;
 let D=new Map;
 for(let b=0;b<2;b++)for(const d of probes[b]){
   const needs=((d&j)?2:1)-pop(d&P);
   if(needs<=0)continue;
   const mask=d&avail;
   if(needs>t||pop(mask)<needs){queryMemo.set(K,-1);return -1}
   if((D.get(mask)??0)<needs)D.set(mask,needs);
 }
 let sparse=[];
 for(const [m,k] of [...D].sort(([a,k],[b,l])=>(pop(a)-k)-(pop(b)-l)))
   if(!sparse.some(([v,q])=>(v&m)===v&&q>=k))sparse.push([m,k]);
 const seen=new Set;
 function go(s,l){
  if(seen.has(s))return -1;seen.add(s);let win=0,best=25;
  for(const [m,k] of sparse){
    const n=k-pop(m&s);if(n>l)return -1;
    if(n>0){const m0=m&~s,slack=pop(m0)-n;if(slack<best){win=m0;best=slack}}
  }
  if(!win)return s;
  while(win){const x=win&-win;win^=x;const win2=go(s|x,l-1);if(win2>=0)return win2;}
  return -1;
 }
 const ans=go(0,t);queryMemo.set(K,ans);return ans;
}
let pass=[];
const fails=new Set;
function trace(T,budget){
 if(!T)return [];
 if(fails.has(T))return null;
 subsets++;
 for(let i=T;i;i&=i-1){
  const j=i&-i,P=T^j;
  const w=audit(P,j,0,budget);
  if(w<0)continue;
  const h=w;
  if(h<0)continue;
  const z=trace(P,budget);if(z)return z.concat([[32-Math.clz32(j),w,h]]);
 }
 fails.add(T);
 return null;
}

 for(const t of B){const a=trace(t,budget);if(a){pass.push([t,a]);break;}}
 results.push([C,budget,Boolean(pass.length),B.length,evals,pass]);
}
console.log(results);

```
