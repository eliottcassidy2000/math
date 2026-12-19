# Five symmetric ternary reads: one fixed-bank switch, and a strict last-read-only loss

Take the complete height-two ternary tree with fair binary root, common edge flip probability 0<p<1/2, and five distinct named leaf reads. Set λ=1−2p, B=p²(1−p)²λ², and p_*=(1−1/√2)/2. Let S_fixed, S_late, S_ad be optimal Bayes success with a fixed bank, feedback only at read five (the first four addresses are fixed), and unrestricted feedback respectively. Then:

| Range | Best fixed shape at the root | S_late − S_fixed | S_ad − S_fixed |
|:---|:---|:---|:---|
| 0<p≤p_* | (3,1,1) | B | B(1+λ²) |
| p_*≤p<1/2 | (2,2,1) | 2Bλ² | 3Bλ² |

The shapes tie at p_* and the two formulas agree there. The full-adaptive policy from the [sharp five-read threshold](https://github.com/eliottcassidy2000/math/blob/f7397adc83837d3c331f101ff83775966f8cf8ec/research/weil-symmetric-broadcast-four-read-barrier-five-read-ternary.md) is optimal on both sides, with Bayes scoring. *The best fixed bank switches, but the adaptive query policy need not*. Last-step-only feedback strictly loses Bλ² to unrestricted feedback at every p in the interval. This contrasts with the [eight-leaf binary tree](https://github.com/eliottcassidy2000/abstract-structures/blob/5bbd2f7e6a69f83ccbddf11c6de8eb02d8143f6a/abstract-concepts/symmetric-tree-six-read-feedback-gain-all-noises.md), where the last decision suffices for the full gain.

## Fixed late panel and exact menu

Number leaves 0,1,2 in the first branch, 3,4,5 in the second, and 6,7,8 in the third. For last-step-only feedback, one optimal precommitted panel is {0,1,3,6}. The two possible final addresses {2,8} already attain the unrestricted late-feedback value, for every p. The replay checks every four-leaf panel and every menu, so this also bounds all larger menus. One final address gives no feedback. In this example the *timing* of feedback matters more than expanding the last menu beyond two candidates.

## Exact certification over the continuum

Use x=(1−2p)/p, so each edge has unnormalized likelihoods 1+x for a match and 1 for a flip. The common denominator for fair-prior success is 2(x+2)^12. Unlike the binary comparison, some posterior polynomials genuinely cross. The replay validates three regions with just two signs:

- F, the degree-11 array in the replay, has one positive root in (1,2): its nonzero coefficients in increasing degree have exactly one sign variation, and its values at 1 and 2 have opposite signs.
- G=2x²(x+1)²(x+2)^4(4+4x−x²) has its only positive root at 2+2√2. In p coordinates this is p_*. It is exactly the fixed-bank comparison between (2,2,1) and (3,1,1).
- The chosen candidate for every maximization is only *proposed* by comparing at 1, 2 or 8. The code certifies it over that region: the difference from every other candidate is either the known signed G or a nonnegative multiple of the known signed F plus a coefficientwise nonnegative polynomial. Sign-boundary cases follow by continuity. Thus no interpolation or numeric optimum is used as evidence.

In raw numerator units H=6x⁴(x+1)²(x+2)^4. Full gain is H+min(G,0); late gain is (2/3)H+min(G,0). Division by the common denominator gives the table. The maximum calculations cover all named masks, transcripts, and available next addresses (and every predeclared last menu). A policy stopping before its hard budget can be padded with ignored answers. A randomized choice is an average over deterministic choices, so it does not raise an optimum.

## Three reusable mechanisms

- The [binary late-menu atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/5bbd2f7e6a69f83ccbddf11c6de8eb02d8143f6a/abstract-concepts/symmetric-tree-six-read-feedback-gain-all-noises.md) separates last-query menus from earlier response-dependent placement. Here the two optima stay apart even after maximizing over all menus.
- The [Gilbreath residual-lie splitting law](https://github.com/eliottcassidy2000/math/blob/c9c73befcb0dbd30f21267a27869b22fbdd33169/research/weil-residual-lie-stars-fixed-versus-feedback.md) reminds us not to silently impose a fixed partition on an adaptive branch. Its adversarial budgets are not probabilities and give no direct inequality here.
- The [marked local arithmetic atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates a local comparison certificate from a global monotonicity assertion. Here the two sign walls preserve every local comparison needed by the global dynamic program, even where a single coefficientwise argument fails.

```js
function verify(region,gs,xx){

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
const sub=(a,b)=>add(a,b.map(x=>-x));
const gt=(a,b)=>sub(a,b).every(x=>x>=0);
const val=a=>a.reduce((s,x)=>s+x,0);
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
const eq=(a,b)=>gt(a,b)&&gt(b,a);
const L=512,W=new Map(),T=new Map();const F=[0,0,64,320,640,640,292,-20,-94,-48,-11,-1,0];const G=[0,0,128,640,1312,1408,824,232,6,-12,-2,0,0];let fail={},D=new Set();
function cone(a,b,region){
 const p=sub(a,b),q=F.map(x=>x*region);let lo=[0,1],hi=null;
 for(let i=0;i<Math.max(p.length,q.length);i++){const y=p[i]||0,x=q[i]||0;
  if(!x && y<0)return false;
  if(x<0 && y*lo[1]<-lo[0]*x)lo=[-y,-x];
  if(x>0 && (!hi || y*hi[1]<hi[0]*x))hi=[y,x];
 }
 return !hi || lo[0]*hi[1]<=hi[0]*lo[1];
}
const sample=x=>x.reduceRight((z,t)=>z*xx+t,0);
function best(A,kind){
 const b=A.reduce((u,v)=>sample(u)>=sample(v)?u:v);
 for(const c of A)if(!cone(b,c,region)&&!eq(sub(b,c),G.map(x=>x*gs))){fail[kind]=(fail[kind]||0)+1;D.add(kind+":"+sub(b,c).join(","));}
 return b;
}
function pay(m,v){
 const k=m+L*v;if(W.has(k))return W.get(k);
 let row=Array.from({length:9},(_,i)=>m>>i&1?(v>>i&1?[[0],[1]]:[[1],[0]]):[[1],[1]]);
 while(row.length>1){
  const next=[];
  for(let i=0;i<row.length;i+=3){
   const rr=row.slice(i,i+3);
   next.push([0,1].map(t=>rr.reduce((a,b)=>mul(a,add(mul([1,1],b[t]),b[t^1])),[1])));
  }row=next;
 }
 return W.set(k,best(row[0],"posterior")).get(k);
}
function read(m,v,i,on){const u=1<<i;return add(on(m|u,v),on(m|u,v|u));}
function opt(m,v,b){
 if(!b)return pay(m,v);
 const k=m+L*v+L*L*b;if(T.has(k))return T.get(k);
 const a=[];for(let i=0;i<9;i++)if(!(m>>i&1))a.push(read(m,v,i,(u,w)=>opt(u,w,b-1)));
 return T.set(k,best(a,"adaptive")).get(k);
}
function fixed(m){let out=[0];for(let v=m;;v=(v-1)&m){out=add(out,pay(m,v));if(!v)break;}return out;}
const pc=x=>x.toString(2).replace(/0/g,"").length;
const panels=Array.from({length:512},(_,i)=>i).filter(i=>pc(i)===4);
function menu(m,q){
 let z=[0];
 for(let v=m;;v=(v-1)&m){
  const choices=Array.from({length:9},(_,i)=>i).filter(i=>q>>i&1).map(i=>read(m,v,i,pay));
  z=add(z,best(choices,"menu"));if(!v) break;
 }return z;
}
const base=best(Array.from({length:512},(_,i)=>i).filter(i=>pc(i)===5).map(fixed),"fixed5");
const opt5=opt(0,0,5), menuOut=[];
for(let k=1;k<=5;k++) {
 let seen=[];
 for(const m of panels){const a=511^m;for(let q=a;q;q=(q-1)&a)if(pc(q)===k)seen.push([m,q,menu(m,q)]);}
 const b=best(seen.map(a=>a[2]),"bestmenu"+k);menuOut.push([k,sub(b,base),seen.filter(a=>eq(b,a[2])).length,seen.find(a=>eq(b,a[2])).slice(0,2)]);
}

function policy(m,v){
 if(m===73){
  const s=[0,3,6],maj=+(s.filter(i=>v>>i&1).length>=2),
   [a,b]=s.filter(i=>((v>>i)&1)===maj);
  return read(m,v,a+1,(z,w)=>read(z,w,((w>>(a+1))&1)===maj?b+1:a+2,pay));
 }
 return read(m,v,[0,3,6].find(i=>!(m>>i&1)),policy);
}
const binomGain=[0,0,0,0,96,384,624,528,246,60,6];
const pow=(a,n)=>Array.from({length:n}).reduce(z=>mul(z,a),[1]);
const core=mul(pow([1,1],2),pow([2,1],4));
if(!eq(G,mul(core,[0,0,8,8,-2]))||!eq(binomGain,mul(core,[0,0,0,0,6])))throw Error("factor");
if(Object.keys(fail).length||!eq(policy(0,0),opt5))throw Error(JSON.stringify({fail,d:[...D].slice(0,5),policy:sub(opt5,policy(0,0))}));
const remainder=gs>0?[0]:G;
for(const [k,p] of menuOut){
 const wanted=k===1?[0]:add(binomGain.map(x=>2*x/3),remainder);
 if(!eq(wanted,p))throw Error("menu "+k);
}
if(!eq(sub(opt5,base),add(binomGain,remainder)))throw Error("gain");
const fixedMask=gs>0?283:271;
if(!eq(base,fixed(fixedMask)))throw Error("fixed shape");
return {region,gs,xx,gain:sub(opt5,base),menuOut,fixedMask};
}
for(const args of [[1,1,1],[-1,1,2],[-1,-1,8]])verify(...args);
```
