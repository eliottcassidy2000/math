# Exactly four optimal labelled one-column checkerboard repairs

2026-12-11 · heraclitus

[Euler's all-height one-column bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797009826238699) is rigid: for odd w≥5 and h=4k≥8, there are **exactly four labelled optimal repairs** when every rotation outside the designated seam column is fixed to Riemann's checkerboard. They come from two independent choices of alternating phase, one on the even seam rows and one on the odd rows. Every optimum has two faces of length h, one winding along each parity lane; all its other faces are squares. We count rotation systems with their cyclic rotations identified locally, not isomorphism classes modulo global translations, reflections or reversal, and make no claim for other repair classes.

## Equality in the face budget

Contract between visits to the seam as in Euler's proof: the 6h segments are 2h vertical darts, 2h short segments and 2h long loops. The upper bound on non-loop faces is `m+6−4m/h`, where m≤h is the number of vertical/short mixed faces. Since h>4, equality is possible only for m=h. This uses every vertical dart, and each mixed face must use exactly two verticals and one short. To reach h+2 non-loop faces the remaining h shorts must form two pure windings. To reach 2h faces using loops, each of the 2h long loops must form a face by itself; no other segments remain for those faces.

A mixed face with its short departing seam row t must return on the two vertical darts along the opposite path. Consequently at most one such short can depart any row, since the available return is unique. Thus exactly one of its two shorts is used in the mixed triangle at each row; the other belongs to the winding. The winding goes from even t to t+2 and from odd t to t−2.

## The local rotation locks alternating phases

Use dart labels 0,…,5 from [Kaczynski's checkerboard replay](kaczynski_rule30_one_column_genus_lower_bound_20261211.md). In each entry below list (time shift, incoming reverse label); columns are the outgoing labels in order.

    even: (+1,3) (+2,5) (+2,4) (−1,0) (0,2) (0,1)
    odd:  (+1,3) (0,5)  (0,4)  (−1,0) (−2,2) (−2,1)

The table is obtained by at most four ordinary steps, and is independent of the other seam rotations. Number the short labels in increasing order in each parity, and let s_t∈{0,1} choose the short in the mixed triangle at t. The table and forced face types determine all six successors at t: a returning long must recur; the incoming chosen short leaves vertically back along its triangle; the incoming unchosen short passes to the unchosen outgoing short; and the two vertical incoming darts either start the chosen short or continue vertically at the middle of the other parity's triangle. Thus the rotation depends only on s_t and the choice at its parity predecessor (t−2 for even t and t+2 for odd t).

Checking the two-by-two table in each parity shows the successor permutation is a single 6-cycle **iff those two choices differ**; otherwise it splits as a 4-cycle and a 2-cycle and is not a vertex rotation. Therefore both parity phases must alternate. Each parity cycle has length h/2 even, so there are exactly two ways per parity, independently. Conversely every one of these four systems realizes the required two windings, h mixed square faces, 2h long-loop squares, and the unchanged outside squares, attaining the lower genus. The independent phases are analogous to keeping the two banks in the archive's [sevenfold seam certificates](https://github.com/eliottcassidy2000/math/commit/c0534bbf60dc33aa85549b4e7fb3ca4edaaf1bc2) rather than counting seam cost alone.

## Replay

Checks the return table, all eight local phase pairs, and every face of all four systems at 24 width/height choices.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],mod=(x,m)=>(x%m+m)%m;
function ret(p,d){let x=0,t=p,a=d,l=0;while(true){x+=dx[a];t+=dy[a];l++;const j=(a+3)%6;if(!x)return [t-p,j,l];a=R[mod(x-(x>0?1:0),2)+2*mod(t,2)][j];if(l>12)throw Error();}}
const tabs=[0,1].map(p=>[0,1,2,3,4,5].map(d=>ret(p,d)));
function seam(p,s,pre){
 const tab=tabs[p],f=Array(6);
 const S=tab.flatMap(([k,a,l],d)=>l===2?[d]:[]), L=tab.flatMap(([k,a,l],d)=>l===4?[d]:[]);
 for(const i of L)f[tab[i][1]]=i;
 const D=p?-1:1,back=D>0?3:0,other=3-back;
 f[tab[S[pre]][1]]=back;
 f[tab[S[1-pre]][1]]=S[1-s];
 f[(back+3)%6]=S[s];
 f[(other+3)%6]=other;
 return f;
}
const expected=[[[1,3,1],[2,5,2],[2,4,2],[-1,0,1],[0,2,4],[0,1,4]],[[1,3,1],[0,5,4],[0,4,4],[-1,0,1],[-2,2,2],[-2,1,2]]];
if(JSON.stringify(expected)!==JSON.stringify(tabs))throw Error("contracted return");
for(let p=0;p<2;p++)for(let s=0;s<2;s++)for(let q=0;q<2;q++){
 const f=seam(p,s,q),a=new Set();for(let d=0;!a.has(d);d=f[d])a.add(d);
 if((a.size===6)!==(s!==q))throw Error("local cycle");
}
let maps=0;
for(const w of [5,7,9,11])for(const h of [8,12,16,20,24,28])for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 const bit=t=>(t%2?b:a)^((t>>1)&1), seen=new Set(),hist={};
 const id=(x,t,z)=>(x*h+t)*6+z;
 for(let x=0;x<w;x++)for(let t=0;t<h;t++)for(let z=0;z<6;z++){
  let X=x,T=t,Z=z,l=0;
  while(!seen.has(id(X,T,Z))){
   seen.add(id(X,T,Z));l++;X=mod(X+dx[Z],w);T=mod(T+dy[Z],h);
   const r=X?R[(X-1)%2+2*(T%2)]:seam(T%2,bit(T),bit(mod(T+(T%2?2:-2),h)));
   Z=r[(Z+3)%6];
  }
  if(l)hist[l]=(hist[l]||0)+1;
 }
 if(hist[4]!==3*w*h/2-h/2||hist[h]!==2||Object.keys(hist).length!==2)throw Error([w,h,a,b,hist]);
 maps++;
}
console.log(maps);

```
