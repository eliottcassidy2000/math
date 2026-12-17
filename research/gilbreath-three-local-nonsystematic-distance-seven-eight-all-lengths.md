# Exact non-systematic three-local distances seven and eight at every length from ten

The systematic three-local [all-size theorem](https://github.com/eliottcassidy2000/math/blob/6cd7c9b7053ff6c90df43291b3fa07c14dcb7863/research/gilbreath-systematic-three-local-full-incidence-range.md) keeps direct flag reads. Here none are required. For every **m≥10** the exact minimum number of **distinct** fixed XOR queries, each on at most three named flags, is
```
ceil(7m/3) at distance 7,    ceil(8m/3) at distance 8.
```
This fills the missing residue classes in the [prior cyclic table](https://github.com/eliottcassidy2000/math/blob/cd5a600fbd849371738c3bc12e77cbc5af6d2dea/research/weil-gilbreath-three-local-tail-biting-distance-all-clock-lengths.md). At 22 flags the budgets are **52 and 59**; at 23 flags, **54 and 62**. The guarantee applies when every nonzero flag difference needs the specified response distance, as for full classification of the named finite repair menus with odd accepting cardinality. It does not enlarge the verified prime prefix.

## One cyclic core and a small cover

Each flag must occur in at least d answers, by the single-flag difference, giving the lower bound. For m≥13 start with the two full cycles C_(1,3), C_(4,9), as in the cyclic table. Their joint response weight is even: each individual cycle has parity equal to the input parity. Every nonzero difference already gives weight at least six. To reach distance 7 or 8, only core words of weight **exactly six** need further checks.

Except at lengths **13,14,17,18,20,21**, those words are exactly the singletons. Thus adding a minimum-size degree-one or degree-two cover on the flags works, without requiring any pair-uniqueness in the cover. Check only that its rows are distinct and do not repeat a core row. At the six exceptions the numbers of additional, nonsingleton weight-six inputs are **26,28,17,6,20,42**, respectively. The small named repairs in the replay hit every one sufficiently often. This is the same principle as [the four-local higher-distance upgrade](https://github.com/eliottcassidy2000/math/blob/0c33eed71e9e0ec92eac822558aacc9ff295ef10/research/gilbreath-24-flags-four-local-optimal-distance-seven-eight.md), but needs a new all-length low-spectrum check and covers with a genuine mod-three remainder.

For the degree-one cover, group consecutive flags into triples and the last remainder. For degree two, start with one checked patch of size 6+(m mod 6), followed by disjoint copies of the checked 6-patch. Each patch uses ceil(2s/3) queries at its size s, and their sizes add with no ceiling loss. Each row stays in one contiguous patch. None of the patches contains the nonwrapping core shapes {0,2,3} or {0,5,9}, up to translation. A wrapping core triple either joins labels near 0 to the last six flags, or has span across distinct patches (the high leg is within the last five flags). This applies on m≥15, with the exceptional shorter cases already checked directly. Thus the infinite construction uses a finite table without any unbounded search.

At m=10,11,12, the replay simply tests explicit fixed banks through every nonzero difference. The respective query counts (distance 7, distance 8) are (24,27), (26,30), and (28,32). The m=11 banks and the m=12 distance-eight bank are selected subsets of the full three-cycle distance-nine construction; the others are explicit triples. Nothing here claims the incidence bound below length ten.

## The six exceptional core lengths

A cyclic word determines a closed walk on the 512-state register of its previous nine bits. The edge cost is the sum of the two core output bits. As in the earlier trellis check, the longest zero-cost path avoiding the zero register has length eight. A closed walk avoiding zero and weighing at most six has at most six positive-cost edges, so its length is at most 54. The bounded exact return computation finds cost six at precisely the listed lengths among m≥13 and sub-six costs only below 13. A closed walk *visiting* zero splits into zero-to-zero excursions. Keep one extra counter, recording whether an excursion has appended one 1 or at least two. The minimum for an excursion appending at least two is eight, while a singleton excursion costs six. Multiple nonzero excursions cost at least twelve. Thus a weight-six cyclic walk meeting the zero register is just a singleton. This proves all-length completeness of the six exceptional cases.

### Archive transfers

- [October tournament loop audit](https://github.com/eliottcassidy2000/math/blob/10bfd1ae4edd18d5a2bb013be1148aa9b32f559e/04-computation/experiments/sierpinski_ocf_20261022/audit_loop4/REPORT.md): the first nonuniversal census layer, not the whole expansion, is where the extra structure is paid. Here the entire extension depends only on one low-weight layer.
- [Fermat ray height fence](https://github.com/eliottcassidy2000/math/blob/f63143534f1d700c3cc5229a6ea4469cce2d4aea/research/fermat-rational-ray-height-fence.md): separate a uniform exclusion region from named exceptional rays. Here a zero-register cut and length bound supply that separation; no number-theoretic Fermat estimate is imported.
- [Named Rule 90 switch chains](https://github.com/eliottcassidy2000/math/blob/9f4cf43e7aedac502139c18f348c44c742f14802/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-SWITCH-CHAINS.md): keep the distinguishing path mark before compressing; here the added counter retains the number of entered ones up to two.
- The [joint-switch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) points to the difference between paying each incidence and checking the shared collision condition. Core and patch checks are compared as actual named queries, not just counts.

### Replay

The return scan is adapted from the linked cyclic table. The extra saturated-one counter, the exact small-core census, and the cover patches are checked separately.

```js
function examine(K,d,P=1){
 const H=Math.max(...K.map(x=>x[1])),S=2**H,M=S-1,J=P*S;
 const T=Array.from({length:J},(_,j)=>{const phase=j/S|0,s=j&M;return [0,1].map(b=>[
    ((phase+1)%P)*S+((2*s+b)&M),
    K.reduce((w,[u,v,mask])=>w+((mask>>phase&1)?b^((s>>(u-1))&1)^((s>>(v-1))&1):0),0)
 ]);});
 const max0=new Int16Array(J).fill(-1),busy=new Uint8Array(J);
 function dfs(s){
   if(max0[s]>=0)return max0[s];if(busy[s])throw Error('zero cycle');
   busy[s]=1;let v=0;
   for(const[t,w]of T[s])if((t&M)&&w===0)v=Math.max(v,1+dfs(t));
   busy[s]=0;return max0[s]=v;
 }
 let L=0;for(let s=0;s<J;s++)if(s&M)L=Math.max(L,dfs(s));
 let excursion=1000;
 // Bellman relaxation below the claimed distance, starting via any first nonzero edge.
 const N=new Int16Array(J).fill(1000);
 for(let a=0;a<P;a++){const [t,w]=T[a*S][1];N[t]=Math.min(N[t],w);}
 for(let it=0;it<J;it++){
   let changed=false;
   for(let s=0;s<J;s++)if((s&M)&&N[s]<1000)for(const[t,w]of T[s]){
     const x=N[s]+w;if(!(t&M))excursion=Math.min(excursion,x);
     else if(x<N[t]){N[t]=x;changed=true;}
   }
   if(!changed)break;
 }
 const B=(L+1)*(d-1),v=new Int16Array(B+1).fill(d);
 for(let start=1;start<S;start++){
   let a=new Int16Array(J).fill(d),z=new Int16Array(J);a[start]=0;
   for(let i=1;i<=B;i++){
     z.fill(d);const off=((i-1)%P)*S;
     for(let s=off+1;s<off+S;s++)if(a[s]<d)for(const[t,w]of T[s]){
        if(t&M)z[t]=Math.min(z[t],a[s]+w);
     }
     if(i%P===0)v[i]=Math.min(v[i],z[start]);
     [a,z]=[z,a];
   }
 }
 return {L,B,excursion,low:[...v].map((w,i)=>[i,w]).filter(([i,w])=>w<d)};
}

const expected=[[1,2],[2,2],[3,2],[4,4],[5,4],[6,2],[7,4],[8,4],[9,4],[10,4],[11,4],[12,4],[13,6],[14,6],[17,6],[18,6],[20,6],[21,6]];
const K=[[1,3,1],[4,9,1]], x=examine(K,7);
if(x.L!==8||x.B!==54||x.excursion!==6||JSON.stringify(x.low)!==JSON.stringify(expected))throw Error("closed walk");
const T=Array.from({length:512},(_,s)=>[0,1].map(b=>[(2*s+b)&511,(b^(s&1)^(s>>2&1))+(b^(s>>3&1)^(s>>8&1))]));
const best=new Uint8Array(1536).fill(8);best[513]=2;let multi=8;
for(let pass=0;pass<1536;pass++){
 let n=0;for(let c=1;c<=2;c++)for(let s=1;s<512;s++)if(best[512*c+s]<8)
  for(let b=0;b<=1;b++){
   const [t,w]=T[s][b],p=Math.min(c+b,2), v=best[512*c+s]+w;
   if(!t){if(p===2)multi=Math.min(multi,v);}else if(v<best[512*p+t]){best[512*p+t]=v;n++;}
  }
 if(!n)break;
}
if(multi!==8)throw Error("multi excursion");
const edge=(n,A)=>A.flatMap(([a,b])=>Array.from({length:n},(_,i)=>[i,(i+n-a)%n,(i+n-b)%n]));
const core=n=>edge(n,[[1,3],[4,9]]);
const bank9=n=>edge(n,[[1,3],[4,9],[1,2]]);
const pc=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
const hist=[[13,26,[[5,1,11],[8,12,9],[7,6,3],[0,10,4],[2]],[[12,2,7],[11,5,0],[1,6,8],[3,9,10],[1,8,2],[5,3,9],[11,10,6],[4,7,12],[4,0]]],[14,28,[[3,1,2],[7,10,4],[6,8,12],[5,13,0],[11,9]],[[5,4,7],[11,2,10],[9,12,6],[0,3,1],[13,8],[5,13,0],[3,7,2],[8,4,1],[6,12,10],[11,9]]],[17,17,[[11,7,6],[3,5,16],[12,2,10],[8,14,4],[15,13,1],[0,9]],[[3,2,14],[10,4,7],[15,8,13],[1,9,16],[0,5,11],[6,12],[3,0,12],[8,1,10],[7,15,6],[14,2,13],[16,9,5],[11,4]]],[18,6,[[7,17,0],[4,15,11],[6,10,13],[9,2,5],[12,3,1],[16,14,8]],[[16,10,6],[8,0,7],[9,4,2],[17,14,1],[13,15,12],[11,3,5],[13,8,7],[11,3,16],[1,4,9],[0,17,5],[2,10,12],[6,14,15]]],[20,20,[[1,8,11],[12,16,10],[13,15,9],[0,3,19],[6,5,2],[14,4,18],[7,17]],[[19,0,9],[10,16,14],[7,18,1],[3,6,8],[17,2,4],[15,13,12],[11,5],[9,5,1],[16,7,2],[0,17,10],[12,15,3],[11,18,6],[4,14,8],[13,19]]],[21,42,[[18,20,13],[16,4,11],[19,5,17],[0,6,1],[2,7,10],[14,8,3],[9,12,15]],[[19,14,7],[1,12,2],[9,11,15],[10,17,5],[20,16,6],[0,18,8],[3,13,4],[16,2,19],[12,17,6],[15,8,18],[11,0,3],[1,5,7],[14,4,13],[10,20,9]]]], patches=[[6,[[3,1,2],[4,0,5],[0,1,2],[3,5,4]]],[7,[[6,2,5],[0,1,4],[4,6,3],[2,1,5],[3,0]]],[8,[[5,7,6],[3,2,1],[0,4],[2,5,0],[7,6,1],[4,3]]],[9,[[3,8,1],[4,7,0],[2,6,5],[8,6,0],[7,4,5],[2,3,1]]],[10,[[4,2,0],[5,3,9],[7,6,1],[4,0,5],[6,3,1],[7,8,9],[8,2]]],[11,[[0,3,5],[9,2,8],[4,7,1],[6,10],[8,1,3],[9,4,10],[7,0,5],[2,6]]]], manual=[[10,7,[[3,4,5],[4,7,9],[8,2,3],[7,5,0],[7,9,2],[7,3,5],[3,7,0],[5,9,4],[6,4,0],[0,1,7],[0,6,2],[1,6,8],[2,8,5],[9,0,2],[9,2,6],[0,6,8],[8,3,9],[3,6,1],[5,3,1],[4,8,6],[8,1,4],[2,7,1],[1,4,5],[0,1,9]]],[10,8,[[1,0,9],[5,2,8],[5,4,7],[7,8,6],[7,2,1],[0,6,8],[9,2,6],[1,8,0],[0,5,2],[2,3,5],[1,5,7],[6,8,4],[0,6,4],[2,3,1],[8,3,1],[9,5,6],[3,2,4],[2,1,5],[9,3,7],[0,4,9],[1,7,0],[8,9,0],[3,4,7],[4,3,0],[3,6,8],[9,5,7],[9,4,6]]],[12,7,[[6,0,9],[6,2,11],[5,10,11],[3,2,9],[8,5,7],[9,0,3],[7,5,4],[2,0,9],[8,3,6],[10,2,9],[7,9,11],[4,8,6],[3,2,4],[1,0,8],[7,10,1],[11,1,5],[3,7,11],[2,4,0],[4,1,8],[4,10,6],[0,10,5],[9,8,4],[10,2,3],[0,10,7],[6,1,3],[7,11,5],[6,1,11],[8,1,5]]]];
const removed=[[11,[6,1,31,7,25,5,0],[11,9,4]],[12,null,[27,21,7,11]]];
function budgets(n,d,R){
 if(R.length!==Math.ceil(n*d/3)||R.some(a=>a.length<1||a.length>3||new Set(a).size!==a.length||a.some(x=>x<0||x>=n)))throw Error("shape");
 const S=R.map(a=>a.reduce((u,i)=>u|1n<<BigInt(i),0n));
 if(new Set(S).size!==S.length)throw Error("repeated");
 for(let i=0;i<n;i++)if(R.filter(a=>a.includes(i)).length<d)throw Error("incidence");
}
function check(n,d,R){
 budgets(n,d,R);let t=999;
 const M=R.map(a=>a.reduce((z,j)=>z|1<<j,0));
 for(let x=1;x<1<<n;x++){let w=0;for(const m of M)w+=pc(x&m)&1;t=Math.min(t,w);}
 if(t!==d)throw Error([n,d,t]);
}
for(const [n,d,R] of manual)check(n,d,R);
for(const [n,a,b] of removed)for(const [d,z] of [[7,a],[8,b]])if(z)check(n,d,bank9(n).filter((_,i)=>!z.includes(i)));
for(const [n,c,A,B] of hist){
 const R=core(n),mask=(1<<n)-1,rot=(x,k)=>((x<<k)|(x>>>(n-k)))&mask;
 let num=0;
 budgets(n,7,R.concat(A));budgets(n,8,R.concat(B));
 const p=[A,B].map(L=>L.map(q=>q.reduce((x,y)=>x|1<<y,0)));
 for(let x=1;x<=mask;x++){
  const w=pc(x^rot(x,1)^rot(x,3))+pc(x^rot(x,4)^rot(x,9));if(w<6)throw Error("core");
  if(w===6){
   num+=Number((x&(x-1))!==0);
   for(let j=0;j<2;j++)if(p[j].reduce((z,m)=>z+(pc(m&x)&1),0)<j+1)throw Error([n,x,j]);
  }
 }
 if(num!==c)throw Error("rare count");
}
function cover(n,c){
 if(c===1){let a=Array.from({length:n},(_,i)=>i),z=[];while(a.length)z.push(a.splice(0,3));return z;}
 const s=6+n%6, R=patches[s-6][1].map(v=>v.slice());
 for(let at=s;at<n;at+=6)for(const v of patches[0][1])R.push(v.map(x=>x+at));return R;
}
for(let n=15;n<=120;n++)if(!hist.some(z=>z[0]===n))for(let c=1;c<=2;c++)budgets(n,6+c,core(n).concat(cover(n,c)));

```
