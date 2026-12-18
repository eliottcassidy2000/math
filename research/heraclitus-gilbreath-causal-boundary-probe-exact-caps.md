# Causal right-end readout lowers the width-four Gilbreath probe cap from 13 to 9

This extends the [mixed-sign fixed-probe census](https://github.com/eliottcassidy2000/math/blob/de429355dbc624cb43c755764d2bfed225d23113/research/gilbreath-mixed-sign-boundary-probe-exact-small-caps.md).
The state is a strip (height box [0,H]^4); append a positive probe
on the left and take adjacent absolute differences. Read the right
endpoint at the start and after each append. The target is the pair
of triangle boundaries, not the whole strip and not a prime-gap claim.

**Result.** At H=3 and odd/even/odd inputs, the optimal causal cap is
**9** at the same six-output horizon at which a fixed drive needs 13.
Even a policy told the complete initial right boundary in advance
cannot win under cap 8. At unrestricted parity, causal cap 8 replaces
fixed cap 11. At other parities, knowing the full right boundary can
be strictly better than seeing it in time order; these are not the
same information model.

## Why the causal decision tree is exact

Let R_j be the right endpoint of the jth difference row of the
initial strip. The starting output is R_0; the first three appended
outputs are R_1,R_2,R_3 independent of the probes. This follows
from one-cell-per-step propagation. At horizon six only the first
three probes can affect output. So a genuinely causal policy can
choose them from R_0, then (R_0,R_1), then (R_0,R_1,R_2); it cannot
use R_3 to choose the third. No policy using later feedback can
get additional information within the same horizon.

For a trial cap, group strips by the right prefix actually known.
At each node choose a positive value of the prescribed parity
and require success on every permissible extension of that prefix.
Once the three probes are chosen, test that no two strips sharing
R and the remaining three outputs have different left boundaries.
This recursive predicate is necessary and sufficient: possible
next observations are exactly the stated prefix extensions, and
the terminal test is the required separation. For a public-right
policy, group by full R at the root; for a fixed drive do not group
until the terminal test. All searches enumerate exact integer data.

A short lower certificate for H=3, odd/even/odd, is the eight strips
in {0,2}³ times {1}. All have full R=(1,1,1,1). Every one of the 64
triples in {1,3,5,7} × {2,4,6,8} × {1,3,5,7} aliases two different
left boundaries from this cube; the replay verifies each collision.
On the upper side at cap 9, the lexicographic first probes for
R_0=0,1,2,3 are respectively 5,9,9,7. The remaining choices are
constructed by the same exact recursion, not granted early access
to the fourth right-boundary entry.

## Complete small-height caps

The parity strings are in chronological order (1 odd, 0 even).
Public means all four entries of R known before the first probe.

| Parity | H=2 fixed / causal / public | H=3 fixed / causal / public | H=4 fixed / causal / public |
|---|---|---|---|
| Any | 7 / 7 / 7 | 11 / 8 / 8 | 16 / 11 / 11 |
| 000 | 10 / 8 / 8 | 12 / 12 / 12 | 18 / 14 / 14 |
| 100 | 11 / 11 / 11 | 11 / 11 / 11 | 18 / 15 / 15 |
| 010 | 10 / 10 / 10 | 12 / 10 / 10 | 16 / 14 / 12 |
| 110 | 11 / 8 / 8 | 11 / 11 / 10 | 17 / 12 / 12 |
| 001 | 10 / 8 / 8 | 12 / 10 / 10 | 18 / 14 / 14 |
| 101 | 9 / 9 / 9 | 13 / 9 / 9 | 17 / 12 / 12 |
| 011 | 9 / 9 / 9 | 11 / 9 / 9 | 17 / 14 / 13 |
| 111 | 7 / 7 / 7 | 11 / 9 / 9 | 17 / 11 / 11 |

A strict gap such as H=4, 010 (causal 14, public 12) is a timing
effect, not a change in boundary equivalence. A public right record
can steer an input before the same entry arrives through the strip.

## Replay (JavaScript)

~~~js

function instance(k,H){
 const bins=[];let ids=0;for(let num=0;num<(H+1)**k;num++){let m=num,s=[];for(let j=0;j<k;j++){s.push(m%(H+1));m=Math.floor(m/(H+1));}let q=s,L=[],R=[];while(q.length){L.push(q[0]);R.push(q.at(-1));q=q.slice(1).map((v,i)=>Math.abs(v-q[i]));}bins.push({s,L:L.join(),R,id:ids++});}
 function split(list,n){const t=new Map();for(const u of list){const q=u.R.slice(0,n).join();if(!t.has(q))t.set(q,[]);t.get(q).push(u);}return [...t.values()];}
 function run(s,x){let c=s.slice(),o=[];for(let t=0;t<2*k-2;t++){for(let j=k-1;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[t]??1)-c[0]);if(t>=k-1)o.push(c[k-1]);}return o.join();}
 function solved(list,x){const seen=new Map();for(const {s,L,R} of list){const z=R.join()+"/"+run(s,x);if(seen.has(z)&&seen.get(z)!==L)return false;seen.set(z,L);}return true;}
 function find(cap,p,mode,detail=false){
  function rec(list,x){const t=x.length;if(t===k-1)return solved(list,x)?true:null;
   for(let y=p<0?1:((p>>t)&1?1:2);y<=cap;y+=p<0?1:2){const tasks=mode==="causal"?split(list,t+2):[list],a=[];let ok=true;
    for(const task of tasks){const v=rec(task,[...x,y]);if(v===null){ok=false;break;}if(detail)a.push([task[0].R.slice(0,t+2).join(),v]);}if(ok)return detail?[y,Object.fromEntries(a)]:true;
   }
   return null;
  }const roots=mode==="public"?split(bins,k):mode==="causal"?split(bins,1):[bins];const out={};for(const r of roots){const a=rec(r,[]);if(a===null)return detail?{fail:r[0].R.slice(0,mode==="public"?k:1),n:r.length}:false;if(detail)out[r[0].R.slice(0,mode==="public"?k:1).join()]=a;}return detail?out:true;
 }
 return {find};
}

const expected=[
 [[7,10,11,10,11,10,9,9,7],[7,8,11,10,8,8,9,9,7],[7,8,11,10,8,8,9,9,7]],
 [[11,12,11,12,11,12,13,11,11],[8,12,11,10,11,10,9,9,9],[8,12,11,10,10,10,9,9,9]],
 [[16,18,18,16,17,18,17,17,17],[11,14,15,14,12,14,12,14,11],[11,14,15,12,12,14,12,13,11]]
];
for(let H=2;H<=4;H++) {
 const {find}=instance(4,H);
 for(const [i,mode] of ["static","causal","public"].entries())
  for(let p=-1;p<8;p++){
   const c=expected[H-2][i][p+1];
   if(!find(c,p,mode)||find(c-1,p,mode))throw Error([H,mode,p,c]);
  }
}
const cube=[];
for(const a of [0,2])for(const b of [0,2])for(const c of [0,2]){
 const s=[a,b,c,1];let v=s,L=[],R=[];
 while(v.length){L.push(v[0]);R.push(v.at(-1));v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}
 if(R.join()!=="1,1,1,1")throw Error("wrong cube");
 cube.push({s,L:L.join()});
}
for(const x of [1,3,5,7])for(const y of [2,4,6,8])for(const z of [1,3,5,7]){
 const seen=new Map();let bad=false;
 for(const {s,L} of cube){
  const c=s.slice(),out=[];
  for(let t=0;t<6;t++){
   for(let j=3;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);
   c[0]=Math.abs(([x,y,z][t]??1)-c[0]);
   if(t>=3)out.push(c[3]);
  }
  const q=out.join();
  if(seen.has(q)&&seen.get(q)!==L)bad=true;
  seen.set(q,L);
 }
 if(!bad)throw Error([x,y,z]);
}
console.log("81 optimal caps and 64 cube obstructions verified");
~~~


## Width five with alternating parity

Weil's [fixed-drive extension](https://github.com/eliottcassidy2000/math/blob/734f575ddda63283e64bfc0cab03b2f995f503c0/research/weil-gilbreath-mixed-sign-probe-caps-width-five-six.md) gives cap 17 at width five, H=3 and odd/even/odd/even. Under the same eight-output horizon, the recursion above gives exact caps **13 causal** and **12 with the full right boundary supplied**. Reproduce with `instance(5,3).find(c,5,mode)` at the displayed caps and one below.
