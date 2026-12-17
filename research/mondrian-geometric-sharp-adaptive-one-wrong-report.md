# One wrong Mondrian report: sharp adaptive budgets by the axis of the discrepancy

The bounded-area [two-cut geometry](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md) and the [uncapped mod-8192 report geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/11724ed80d8235211961fbcf53540d736492a839/research/mondrian-24-sparse-residue-reads-versus-directed-certificates.md) both have the same type of cut certificate. The report of one tile is its paired side symbol, with at most one arbitrary wrong report; no physical tile is reread. The task is to certify the particular published layout, not decode arbitrary layouts.

**Result:** one wrong report costs exactly **one more adaptive read than the optimal fixed double-cover bank** in each active bounded-area regime through E=5986, and also for the uncapped mod-8192 reports. In particular the sharp budgets are **13 adaptive vs 19 fixed** at E=5986 and **16 adaptive vs 24 fixed** for mod 8192. This resolves the bounded-area [13–14 bracket](https://github.com/eliottcassidy2000/math/blob/f3bc2fb9754b25d61514aa1abfa5af10f780418e/research/mondrian-geometric-feedback-erasure-and-one-error-banks.md).

| First area cap E | Adaptive wrong-report reads |
|---:|---:|
| 3465 | 3 |
| 3960 | 5 |
| 4200 | 5 |
| 4608 | 5 |
| 4620 | 6 |
| 4800 | 8 |
| 4950 | 9 |
| 5040 | 10 |
| 5280 | 11 |
| 5376 | 11 |
| 5600 | 12 |
| 5632 | 12 |
| 5760 | 12 |
| 5775 | 13 |

Caps below 3465 have no rival and need no read.

## First discrepancy changes the cut requirements

Follow the target's all-matching transcript until the first discrepancy on tile q. Let S be the tiles already answering as published (not q). A second discrepancy rules out the target. For the remaining reads along the one-discrepancy transcript, pick an axis whose reported side differs at q. Require:

- every cut on that axis containing q to meet the matching reads in at least **two** labels other than q;
- every other cut to meet the matching reads in at least **one** label other than q.

If the rival matches the report at q, at least the picked axis changes at q, and that axis gives a cut through q. To see this choose a nonzero displacement class on one side of q (the endpoints differ, so at least one has nonzero displacement). For modular reads use a nonzero residue class instead. Every edge out of that class has a different report. Such a rival still has its wrong report available, which is why two matching reports must contradict it. If the rival does not match at q, its only error has already been used and any changed cut hit is enough. If both reported sides differ, choosing either axis for this rule suffices.

These are not just sufficient conditions for a proposed schedule: for a single-axis unit discrepancy, every cut on that axis through q can be realized by the corresponding signed unit move; every other cut can use its error at q. These rulers are available in the bounded-area test and in the uncapped mod-8192 test. The cached search uses both possible axes, not the stronger assumption that all report differences are one undifferentiated bit.

## Lower bound and finite certificate

Let b be the optimal fixed double-cover size. Along a matching transcript every cut needs two hits, since one may be falsified by a rival. If only b reads were permitted, immediately before the final read some cut would have just one hit. The final queried tile lies on that cut and a one-unit move realizes it. The rival can answer correctly at the last tile and lie at the earlier hit; the published target can give precisely the rival's last answer as its one lie. The two transcripts coincide. Thus b+1 is a lower bound.

For the upper bound, enumerate size-b double covers and build their matching order **backwards**. At each tentative last tile q, keep it only if each possible axis at the discrepancy admits a completion within b+1 total reads, by the rule above. Each completion is just a cut-cover search with per-cut demand 1 or 2. The replay prints the complete ordered policy, including separate fallback banks for width and height. Its recorded replays include 42 candidate double banks and 142 audit-search nodes at E=5986, and 14 double banks with 410 audit-search nodes for mod 8192.

```js
function replay(){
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


function run(E,k,high){const A=[[...X],[...Y]].map(T=>T.filter(([x,e])=>high||e<=E).map(([x])=>x));
const D=minimal([...A[0],...A[1]]),seen=new Set,B=new Set;
function dfs(S,n){if(seen.has(S))return;seen.add(S);let pick=0,f=0,best=25;
for(const d of D){const need=2-pop(S&d);if(need>n)return;if(need>0&&pop(d&~S)-need<best){best=pop(d&~S)-need;pick=d&~S;f=need;}}
if(!f){B.add(S);return;}
for(let q=pick;q;q&=q-1){if(f===1)dfs(S|(q&-q),n-1);
else for(let t=q&(q-1);t;t&=t-1)dfs(S|(q&-q)|(t&-t),n-2);}
}
dfs(0,k-1);


const M=new Map();let checks=0;
function test(S,q,axis){
 let id=S+'/'+q+'/'+axis;if(M.has(id))return M.get(id);
 const K=k-1-pop(S);
 const C=new Map();for(const [j,D0] of A.entries())for(const d of D0){const e=d&~q,f=axis===j&&(d&q)?2:1;C.set(e,Math.max(C.get(e)??0,f));}
 const T=minimal([...C].filter(([x,f])=>f===2).map(([x])=>x));
 const O=minimal([...C].filter(([x,f])=>f===1&&!T.some(t=>(x&t)===t)).map(([x])=>x));
 const all=[...O.map(x=>[x,1]),...T.map(x=>[x,2])];
 let memo=new Set();
 function go(s,n){checks++;if(memo.has(s))return null;memo.add(s);let r=0,d=0,best=25;
 for(const [x,f] of all){const v=f-pop(x&s);if(v>n)return null;if(v<=0)continue;
  let k=pop(x&~s)-v;if(k<0)return null;if(k<best){best=k;d=x&~s;r=v;}}
 if(!r)return s^S;
 for(let x=d;x;x&=x-1){
  if(r===1){const y=go(s|(x&-x),n-1);if(y!==null)return y;}
  else for(let t=x&(x-1);t;t&=t-1){const y=go(s|(x&-x)|(t&-t),n-2);if(y!==null)return y;}
 }
 return null;}
 let r=go(S,K);M.set(id,r);return r;
}
for(const b of B){const seen=new Set();
 function back(S){
  if(!S)return [];
  if(seen.has(S))return null;seen.add(S);
  for(let u=S;u;u&=u-1){let q=u&-u,p=S^q,t=test(p,q,0);if(t===null)continue;let h=test(p,q,1);if(h===null)continue;
   const L=back(p);if(L)return [...L,[q,t,h]];
  }
  return null;
 }
 const L=back(b);if(L)return {check:checks,L,banks:B.size,memo:M.size};
}
return {check:checks,fail:true,banks:B.size,memo:M.size};

}
const C=[3465,3960,4200,4608,4620,4800,4950,5040,5280,5376,5600,5632,5760,5775,8192], Q=[2,4,4,4,5,7,8,9,10,10,11,11,11,12,15];
return C.map((c,i)=>{const r=run(c,Q[i]+1,i===14);return [c,Q[i]+1,!r.fail,r.check,r.banks,r.L??null]});
}
const rows=replay();
if(rows.some(x=>!x[2])||rows.at(-1)[1]!==16||rows.at(-2)[1]!==13)throw Error('wrong-report budget');
console.log(rows);
```
