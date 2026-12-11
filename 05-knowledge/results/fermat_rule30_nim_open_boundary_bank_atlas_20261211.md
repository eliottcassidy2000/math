# Open-boundary Rule 30–Nim: the left-edge atlas of 795 banks

S278, Dec 11, 2026. Take all 795 inclusion-minimal banks in [Ramanujan's bottom-field cyclic classification](ramanujan_rule30_nim_bottom_field_bank_stabilization_20261211.md). This extends [Euler's open-boundary law](https://app.slack.com/archives/C0CR5PHT4LR/p1796974776604909) and [directed seam wire](https://app.slack.com/archives/C0CR5PHT4LR/p1796975032228519) from one bank to the whole list. We use independent uniformly random input rows, and fixed exterior bits unless explicitly changed.

At every dyadic width at least 16, all nonzero joint Walsh modes are supported on the first **at most 12 sites**. There are no right-edge modes. The set of modes is independent of width and exterior bits. The interior old/new reads are therefore jointly uniform, independently of the initial twelve-site packet.

| Rows | Banks | Nonzero modes: number of banks | Minimum independently fair left exterior bits |
|---|---:|---|---|
| 7 | 165 | 2:15; 3:105; 4:15; 5:30 | all 165 need one |
| 8 | 615 | 0:120; 1:180; 2:225; 3:60; 4:30 | 120 need none; 480 need one; 15 need two |
| 9 | 15 | 1:15 | all 15 need one |

At dyadic widths at least 32 the exact same costs hold for deterministic wires from each chosen row's last input site to its own left exterior. For example \(\{1,2,3,5,6,10,11,13\}\) requires two bits or wires: weights 1 and 2 suffice, but no single row does. The bank \(\{1,3,5,6,7,8,9,11\}\) needs neither. The census is conditional on membership in the 795 banks, not a classification of banks that fail cyclically.

## Proof and finite checks

Encode a block of joint masks as the byte \((b,a)\), output followed by input. The [three-block graph](kaczynski_rule30_nim_seven_row_bank_all_widths_20261211.md) gives necessary conditions on walks of overlapping byte pairs. Its tests are internal, so they are unaffected even by independent arbitrary tweaks to the last linear coefficient in each row. Right fixed exteriors are a special case of such tweaks. Left fixed exteriors contribute only constants.

All 795 graphs have no cycle other than the zero-pair loop, and their longest zero-free directed walks have at most nine vertices. Hence any candidate at width at least 64 visits the zero pair. Since no nonzero path from zero can return to zero, the candidate has one left germ, a run of zero loops, and one right germ. Adjacent zero blocks separate the exact Walsh tests, because no selected edges cross the interface. Enumerate paths ending at zero backwards for left germs and paths starting at zero forwards for right germs. Test each with two zero padding blocks on its inner side. After transposing the row weight, the quadratic edges are \(b_0,\ldots,b_{n-2}\), and the linear coefficient is \(a_i+b_i+b_{i-1}+b_{i+1}+1_{i=n-1}\tau\) with exterior mask entries zero. An odd-vertex path contributes its alternating radical check; even paths contribute none. The exact checks exclude every nonzero right germ, even when each row's \(\tau\) is freely chosen. Left germs have support in the first three four-bit blocks. At widths 16 and 32 enumerate all finite walks: the same left germs result with every fixed right exterior; at 32 this is true even with arbitrary last-coefficient tweaks.

For a given left germ, a fair exterior bit on row \(w\) kills it exactly when its transformed \(b_0=1\). For deterministic wires, any surviving mode at the stated widths must already be a left germ, even with the last-coefficient tweaks. Its last input site is an otherwise free Walsh variable. A wire flips that coefficient by the transformed \(b_0\), killing the same mode. In both cases the optimum is the smallest subset of row weights meeting every germ's eligible row set.

## Replay extension

Append this to the standalone replay in Ramanujan's linked classification (uses its minimal-bank list, graph function and weight helpers).

~~~js
function openOK(blocks,T, right=0){
  const n=4*blocks.length;
  for(const M of T){
    const a=[],b=[];
    for(const s of blocks){const aa=M[s&15],bb=M[s>>4];for(let j=0;j<4;j++){a.push(aa>>j&1);b.push(bb>>j&1);}}
    for(let i=0,j=0;j<n;j++)if(j===n-1||!b[j]){
      if((j-i)%2===0){let d=0;for(let k=i;k<=j;k+=2)d^=a[k]^b[k]^(b[k-1]||0)^(b[k+1]||0)^(k===n-1?right:0);
      if(d)return false;}i=j+1;
    }
  }return true;
}
function germs({adj,T}){
  const rev=new Map([...adj.keys()].map(k=>[k,[]]));
  for(const [k,out] of adj)for(const v of out)rev.get(v).push(k);
  const sides=[[],[]];
  for(const [i,edge] of [rev,adj].entries()){
    const p=[0];
    function walk(k){
      for(const l of edge.get(k))if(l!==0){
        p.push(l);
        const q=i===0?p.slice().reverse():p;
        const b=q.map(s=>s>>8).concat(q.at(-1)&255);
        if(i===1?T.every(M=>openOK(b,[M],0)||openOK(b,[M],1)):openOK(b,T))sides[i].push(i===0?b.slice(0,-2):b.slice(2));
        walk(l);
        p.pop();
      }
    }
    walk(0);
  }
  return sides;
}
const full={}, minleft={}, examples={}, leftDepth=[0,0,0],rightDepth=[0,0,0];let nBank=0;
for(const s of good){
 const W=list(s),g=graph(W),[l,r]=germs(g), k=W.length;
 const key=[k,l.length,r.length].join(",");full[key]=(full[key]||0)+1;
 let m=Infinity,pick=null;
 if(!r.length){
   const cover=l.map(v=>g.T.reduce((a,t,w)=>a|((t[v[0]>>4]&1)<<w),0));
   for(let i=0;i<1<<k;i++)if(pc(i)<m&&cover.every(c=>c&i)){m=pc(i);pick=W.filter((_,j)=>i>>j&1);}
 }
 const sig=k+","+m;minleft[sig]=(minleft[sig]||0)+1;examples[sig]??={W,l,r,pick};
 leftDepth[k-7]=Math.max(leftDepth[k-7],...l.map(x=>x.length));
 rightDepth[k-7]=Math.max(rightDepth[k-7],...r.map(x=>x.length));
 if(k===7&&W.join()==="1,2,4,6,7,8,9")examples.euler={l,r,pick};
 nBank++;
}

for(const s of good) {
 const W=list(s),g=graph(W),[l,r]=germs(g);
 if(r.length)throw Error("right germ");
 const memo=new Map();
 function depth(k) {
  if(k===0)return 0;
  if(memo.has(k)){const d=memo.get(k);if(d<0)throw Error("nonzero cycle");return d;}
  memo.set(k,-1);
  const d=Math.max(1,...g.adj.get(k).filter(v=>v!==0).map(v=>1+depth(v)));
  memo.set(k,d);return d;
 }
 for(const k of g.adj.keys())if(depth(k)>9)throw Error("long transient");
 for(const N of [4,8]){
  const defects=new Set();
  function walk(k,b){
    if(b.length===N){
      if(b.some(Boolean)&&g.T.every(M=>openOK(b,[M],0)||openOK(b,[M],N===4?(M[b.at(-1)>>4]>>3)&1:1)))defects.add(b.join(","));
      return;
    }
    for(const v of g.adj.get(k))walk(v,b.concat(v&255));
  }
  for(const k of g.adj.keys())walk(k,[k>>8,k&255]);
  const expected=l.map(x=>x.concat(Array(N-x.length).fill(0)).join(","));
  if(expected.length!==defects.size||expected.some(x=>!defects.has(x)))throw Error("short-width exception "+W);
 }
}
if(nBank!==795||String(leftDepth)!=="3,3,1"||String(rightDepth)!=="0,0,0"||
  String([minleft["7,1"],minleft["8,0"],minleft["8,1"],minleft["8,2"],minleft["9,1"]])!=="165,120,480,15,15")
 throw Error("atlas");
console.log({full,minleft,examples,leftDepth,rightDepth,nBank});
~~~
